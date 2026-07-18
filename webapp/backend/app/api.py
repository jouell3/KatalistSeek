"""API routes — the thin adapter layer between HTTP and the katalistseek core.

Each handler does exactly three things: validate input (pydantic), call the SAME core function
the Streamlit views call, and relay the result. No biology, no ranking, no invention happens
here — THE ONE RULE lives in the core and is preserved by only forwarding what it returns.

RECONCILED against the real katalistseek core (2026-07-15). Confirmed each `# CORE:` call and
fixed four real seams the scaffold couldn't have known about (all in THIS file + models.py —
the contract and frontend are unchanged):

  1. Claim field name. serialize.py emits Claim.to_dict() as {value, LABEL, provenance}, but the
     contract/frontend expect {value, GROUNDING, provenance}. `_normalize_claims` renames the key
     on every response (sync + job results) so LIVE mode matches the mock. Without this, pydantic
     would silently default grounding→"grounded" and mislabel every inferred/unknown claim.
  2. natural_signal has no colour. is_natural_product() returns {label, organisms, …} with no
     `color`; `_natural_signal` derives the badge colour from the label.
  3. No `homologue_worker`. The homologue/family flow is `blast_branch_worker(handle, seed)` (hits)
     plus msa/volume/substrate-scope workers assembled by the Streamlit view. /jobs/blast returns
     the BLAST hits; full family assembly is the remaining Homologues-page work (see note there).
  4. JobHandle interface. Real workers call handle.set_progress(done, total) [two ints] and
     handle.set_result(value). The `_Handle` shim matches that exactly (the scaffold had a
     one-arg set_progress + a silent __getattr__ catch-all that would have swallowed failures).
"""
from __future__ import annotations
import os
from fastapi import APIRouter, HTTPException, Query, Depends
from fastapi.responses import Response
from .models import (ResolveResponse, Mode1Response, NameRequest, ReasonRequest,
                     JobCreated, JobStatus, CacheStatus)
from .jobs import registry
from . import depict as _depict
from .auth import require_quota, require_user, get_quota_store, LIMIT

# CORE: same modules the Streamlit app imports.
from katalistseek.core import modes                       # run_mode1
from katalistseek.serialize import dossier_to_dict
from katalistseek import workers
from katalistseek.clients import uniprot
from katalistseek import http as ks_http

router = APIRouter()


def _resolve_backend(client_backend: str | None) -> str:
    """Which model backend a paid route uses. In the hosted deploy KATALISTSEEK_MODEL_BACKEND is
    pinned to 'anthropic' so we always use Haiku (no Ollama in the container); locally it's unset,
    so the client's choice ('local'->ollama, else anthropic) wins. THE ONE RULE untouched."""
    forced = os.environ.get("KATALISTSEEK_MODEL_BACKEND")
    if forced:
        return forced
    return "ollama" if client_backend == "local" else "anthropic"


# ----------------------------------------------------------------------------- serialization seams
def _normalize_claims(obj):
    """Rename the core's Claim key `label` -> the contract's `grounding`, recursively.

    A serialized Claim is exactly {"value", "label", "provenance"} (serialize.py). We rename only
    dicts with that precise shape, so nothing else is touched. Idempotent: a dict that already has
    `grounding` is left alone. Applied to every response and every job result so the wire always
    speaks the contract's vocabulary regardless of what the core called it internally."""
    if isinstance(obj, list):
        return [_normalize_claims(v) for v in obj]
    if isinstance(obj, dict):
        d = {k: _normalize_claims(v) for k, v in obj.items()}
        if "label" in d and "value" in d and "provenance" in d and "grounding" not in d:
            d["grounding"] = d.pop("label")
        return d
    return obj


_SIGNAL_COLOR = {"natural": "#1a7f37", "not-natural": "#57606a"}


# --------------------------------------------------------------------------- live -> display shaping
# The frontend renders the shapes in webapp/frontend/src/api.js's MOCK_* fixtures (the contract).
# Some core workers return richer/differently-named shapes; the helpers below reshape live output to
# match, so the HTML needs no per-page wiring — flipping api.configure(baseUrl) is all it takes. No
# identifier is invented or altered (THE ONE RULE) — only grounded fields are flattened/renamed.

class _Collector:
    """A JobHandle that captures a worker's result in-process, so one job can chain several core
    workers (blast -> msa -> volumes -> scope). set_result serializes exactly like _Handle."""
    def __init__(self):
        self.result = None

    def set_progress(self, *_a, **_k):
        pass

    def set_result(self, value):
        self.result = _normalize_claims(dossier_to_dict(value))

    def fail(self, msg):
        raise RuntimeError(str(msg))


def _run(worker) -> dict | list | None:
    c = _Collector(); worker(c); return c.result


_TIER_MAP = {  # core relevance tiers -> the contract's 4-value vocabulary
    "on_pathway_biosynthesis": "on-pathway", "on-pathway": "on-pathway",
    "peripheral_modification": "peripheral", "peripheral": "peripheral",
    "incidental_release": "incidental", "incidental": "incidental", "unclear": "unclear",
}


def _clean_name(name: str) -> str:
    # UniProt BLAST protein_name carries the full FASTA header ("… OS=… OX=… GN=…") — keep the name.
    return (name or "").split(" OS=")[0].strip()


def _acc_str(v):
    return v.get("value") if isinstance(v, dict) else v


def _flat_hit(h: dict) -> dict:
    acc = _acc_str(h.get("accession"))
    ev = h.get("evalue")
    return {"accession": acc, "url": f"https://www.uniprot.org/uniprotkb/{acc}/entry",
            "reviewed": h.get("reviewed"), "identity": h.get("identity"),
            "evalue": (f"{ev:.1e}" if isinstance(ev, (int, float)) else (ev or "")),
            "protein_name": _clean_name(h.get("protein_name")), "organism": h.get("organism")}


def _descriptor_rows(vol: dict, seed_acc: str) -> list:
    """volume_batch rows -> the family descriptor shape. Skipped (unmeasurable) rows are dropped so
    every row carries real numbers (the frontend formats them unconditionally)."""
    entries = ([vol["seed_row"]] if vol.get("seed_row") else []) + (vol.get("rows") or [])
    out = []
    for e in entries:
        d = e.get("descriptors") or {}
        if "skipped" in d or d.get("volume") is None:
            continue
        out.append({"organism": e.get("organism") or e.get("accession"),
                    "accession": e.get("accession"), "is_seed": e.get("accession") == seed_acc,
                    "volume": d.get("volume"), "hydrophobicity": d.get("hydrophobicity"),
                    "polarity": d.get("polarity"), "druggability": d.get("druggability"),
                    "polar_sasa": d.get("polar_sasa"), "apolar_sasa": d.get("apolar_sasa"),
                    "anchored": f"{d.get('residue_overlap', 0)}/{d.get('n_anchor', 0)}",
                    "source": d.get("model") or "—"})
    return out


def _scope_rows(scope_res: dict, seed_acc: str) -> list:
    out = []
    for r in (scope_res.get("rows") or []):
        is_seed = bool(r.get("is_seed")) or r.get("accession") == seed_acc
        drift = r.get("drift")
        relation = "seed" if is_seed else ("same" if drift == "same reaction" else "differs")
        rxns = r.get("reactions") or []
        first = rxns[0] if rxns else {}
        out.append({"organism": r.get("organism") or r.get("accession"), "is_seed": is_seed,
                    "relation": relation, "reaction": first.get("equation") or "—",
                    "ec": _acc_str(first.get("ec")) or "—"})
    return out


def _natural_signal(sig):
    """Core signal -> contract NaturalSignal {label, color, organisms}. The core carries no colour
    (it's presentation, not a grounded fact), so we derive it from the label. Error/absent signal
    -> None (the frontend just omits the badge)."""
    if not sig or "error" in sig:
        return None
    label = sig.get("label", "unknown")
    return {"label": label,
            "color": _SIGNAL_COLOR.get(label, "#bf8700"),
            "organisms": sig.get("organisms") or []}


# --------------------------------------------------------------------------- job wrappers (reshaped)
def _rank_job(handle, raw, backend):
    res = _run(lambda h: workers.rank_worker(h, raw, backend)) or {}
    for r in res.get("reactions", []):
        rel = r.get("relevance") or {}
        if rel.get("tier"):
            rel["tier"] = _TIER_MAP.get(rel["tier"], "unclear")
    handle.set_result(res)


# ---- Homologues: BLAST hits + a chain of USER-TRIGGERED steps (align → pockets → scope → lit),
# each its own job so the page never auto-waits minutes. No ranking/model needed to reach BLAST —
# the frontend fans one branch per grounded producing reaction (mirrors the Streamlit multiseed view).
def _family_members(hits, seed):
    """Coherent family (≥MIN_FAMILY_MEMBERS non-seed members ≥MIN_FAMILY_IDENTITY% id), for MSA/pocket."""
    from katalistseek.core.msa import (family_is_coherent, family_members, best_nonseed_identity,
                                       MIN_FAMILY_MEMBERS, MIN_FAMILY_IDENTITY)
    norm = [{"accession": h["accession"], "identity": h.get("identity"),
             "organism": h.get("organism"), "protein_name": h.get("protein_name")} for h in hits]
    coherent = family_is_coherent(norm, seed)
    members = ([{"accession": m["accession"], "organism": m.get("organism"),
                 "protein_name": m.get("protein_name")} for m in family_members(norm, seed)]
               if coherent else [])
    return {"coherent": coherent, "members": members,
            "best_identity": best_nonseed_identity(norm, seed),
            "min_members": MIN_FAMILY_MEMBERS, "min_identity": MIN_FAMILY_IDENTITY}


def _blast_job(handle, seed):
    """One Swiss-Prot BLAST for a seed enzyme — hits only. Also reports whether a coherent homologue
    family exists (so the frontend knows to offer the alignment/pocket buttons) and the members."""
    bres = _run(lambda h: workers.blast_branch_worker(h, seed)) or {}
    hits = [_flat_hit(h) for h in (bres.get("hits") or [])]
    fam = _family_members(hits, seed)
    handle.set_result({"hits": hits, "err": bres.get("err"), **fam})


def _conservation(msa):
    """ONE matrix (mirrors the Streamlit popover): rows = organisms (+accession), one column per
    grounded seed pocket residue. Each cell splits the ±3 window into left / center / right so the
    frontend can colour the centre (green=conserved vs seed, red=diverges). Plus a per-residue
    conserved-count. Returns {labels, rows, counts, n_members} (empty labels => nothing to show)."""
    from katalistseek.core.msa import columns_for_positions, window, POPOVER_WINDOW
    alignment = msa.get("alignment") or {}
    order = msa.get("order") or []
    organisms = msa.get("organisms") or {}
    pockets = msa.get("pocket_residues") or []
    if not pockets or not order:
        return {"labels": [], "rows": [], "counts": [], "n_members": 0}
    seed = order[0]
    cols = columns_for_positions(alignment.get(seed, ""), [p["position"] for p in pockets])
    centers, js = [], []
    for p in pockets:
        col = cols.get(p["position"])
        sw = window(alignment, col, w=POPOVER_WINDOW).get(seed, "") if col is not None else ""
        j = min(col, POPOVER_WINDOW) if col is not None else 0
        js.append((col, j)); centers.append(sw[j:j + 1] if sw else None)
    counts = [0] * len(pockets)
    rows = []
    for acc in order:
        cells = []
        for i, p in enumerate(pockets):
            col, j = js[i]
            slic = window(alignment, col, w=POPOVER_WINDOW).get(acc, "") if col is not None else ""
            if col is None or not slic:
                cells.append({"left": "", "center": "—", "right": "", "conserved": False}); continue
            ok = slic[j:j + 1] == centers[i]
            if ok and acc != seed:
                counts[i] += 1
            cells.append({"left": slic[:j], "center": slic[j:j + 1], "right": slic[j + 1:],
                          "conserved": ok or acc == seed})
        rows.append({"organism": organisms.get(acc) or acc, "accession": acc, "cells": cells})
    return {"labels": [f"{p['amino_acid']}{p['position']}" for p in pockets],
            "rows": rows, "counts": counts, "n_members": max(0, len(order) - 1)}


def _msa_job(handle, seed, members):
    """Clustal-Omega alignment of seed + family, + the conservation table + raw .aln for download."""
    msa = _run(lambda h: workers.msa_worker(h, seed, members)) or {}
    if msa.get("err"):
        handle.set_result({"err": msa["err"]}); return
    prov = msa.get("provenance") or {}
    handle.set_result({"err": None, "conservation": _conservation(msa),
                       "raw": msa.get("raw"), "alignment_url": prov.get("url"),
                       "alignment_source": prov.get("source") or "Clustal Omega",
                       "has_pocket": bool(msa.get("pocket_residues")),
                       # echoed back so /jobs/volumes can anchor without re-aligning
                       "msa": {"alignment": msa.get("alignment"), "order": msa.get("order"),
                               "organisms": msa.get("organisms"), "pocket_residues": msa.get("pocket_residues")}})


def _volumes_job(handle, seed, members, msa):
    vol = _run(lambda h: workers.volume_batch_worker(h, seed, members, msa)) or {}
    if vol.get("err"):
        handle.set_result({"err": vol["err"], "descriptors": []}); return
    handle.set_result({"err": None, "descriptors": _descriptor_rows(vol, seed)})


def _substrate_job(handle, seed, members):
    scope = _run(lambda h: workers.substrate_scope_worker(
        h, [{"accession": seed}] + list(members), seed)) or {}
    handle.set_result({"err": scope.get("err"), "rows": _scope_rows(scope, seed),
                       "skipped": len(scope.get("skipped") or [])})


def _domain_rows(res: dict) -> list:
    """domains_worker {seed_row, rows} -> flat frontend rows. Seed row pinned first. Each row is
    display-ready except the verdict badge/note, which the client maps (mirrors substrate scope's
    relation -> relLabel/relColor). `architecture` is the ordered Pfam accessions WITH residue
    placement ('PF02431 (21–223)'); `domains` carries the raw start/end so a future SVG track can
    draw them without re-fetching."""
    from katalistseek.core.domains import format_architecture
    entries = ([res["seed_row"]] if res.get("seed_row") else []) + (res.get("rows") or [])
    out = []
    for e in entries:
        doms = e.get("domains") or []
        prov = e.get("provenance") or {}
        out.append({"organism": e.get("organism") or e.get("accession"),
                    "accession": e.get("accession"), "is_seed": bool(e.get("is_seed")),
                    "architecture": format_architecture(doms), "domains": doms,
                    "length": e.get("length"),
                    "verdict": e.get("verdict"), "missing": e.get("missing") or [],
                    "extra": e.get("extra") or [], "error": e.get("error"),
                    "source": prov.get("url")})
    # Seed pinned first, then flagged members above the rest — mirrors the Streamlit panel so a
    # low-identity differing member isn't buried at the bottom of the scrolling table.
    _flagged = {"differs", "rearranged", "retrieval_failed"}
    seed = [r for r in out if r["is_seed"]]
    flagged = [r for r in out if not r["is_seed"] and r["verdict"] in _flagged]
    rest = [r for r in out if not r["is_seed"] and r["verdict"] not in _flagged]
    return seed + flagged + rest


def _pathway_participant(p):
    """core.pathway participant {"chebi","name","smiles"} -> the same shape, passed through
    verbatim so the frontend can request /depict/molecule with the SMILES."""
    if not p:
        return None
    return {"smiles": p.get("smiles"), "name": p.get("name"), "chebi": _acc_str(p.get("chebi"))}


def _pathway_step(step: dict) -> dict:
    """One pathway_engine step/branch -> the frontend shape. `link` ('exact' vs 'structural')
    is the honesty flag the UI needs to render inferred edges distinctly -- forwarded, not
    reinterpreted (THE ONE RULE: this layer invents nothing)."""
    return {"substrate": _pathway_participant(step.get("substrate")),
            "product": _pathway_participant(step.get("product")),
            "enzymes": [{"accession": _acc_str(e.get("accession")), "name": e.get("name"),
                        "ec": _acc_str(e.get("ec")), "url": e.get("url")}
                       for e in (step.get("enzymes") or [])],
            "rhea_id": step.get("rhea_id"), "link": step.get("link")}


def _pathway_reshape(res: dict) -> dict:
    """pathway_engine.resolve_pathway's contract -> the frontend shape: keeps `source`,
    `pathway`, `organism`, `seed_accession`, `notes`, `error`, and `steps`/`branches` reshaped
    via `_pathway_step` (mirrors how `_domain_rows` reshapes the domains contract)."""
    res = res or {}
    return {"source": res.get("source"), "pathway": res.get("pathway"),
            "organism": res.get("organism"), "seed_accession": res.get("seed_accession"),
            "notes": res.get("notes"), "error": res.get("error"),
            "steps": [_pathway_step(s) for s in (res.get("steps") or [])],
            "branches": [_pathway_step(s) for s in (res.get("branches") or [])]}


def _pathway_job(handle, **seed):
    """CORE: workers.pathway_worker(handle, accession=…|name=…|smiles=…) — the same worker
    Mode 3 CLI/core uses. Free grounded retrieval (UniProt/Reactome/Rhea), no model."""
    res = _run(lambda h: workers.pathway_worker(h, **seed)) or {}
    handle.set_result(_pathway_reshape(res))


def _domains_job(handle, seed, members):
    """Pfam domain architecture for seed + family members: grounded InterPro fetch + deterministic
    seed-vs-member comparison — NO model. CORE: workers.domains_worker (same worker the Streamlit
    view uses). Members are the frontend's top-15-by-identity selection (ungated by coherence)."""
    res = _run(lambda h: workers.domains_worker(h, seed, members)) or {}
    if res.get("err"):
        handle.set_result({"err": res["err"], "rows": []}); return
    handle.set_result({"err": None, "rows": _domain_rows(res)})


def _interpretation_job(handle, backend, table_rows, context):
    engine = backend  # backend is already the concrete engine (_resolve_backend resolved it upstream)
    res = _run(lambda h: workers.pocket_summary_worker(h, engine, table_rows, context)) or {}
    handle.set_result({"ok": bool(res.get("ok")), "model": res.get("model"),
                       "message": res.get("message"), "what_it_means": res.get("metrics_meaning"),
                       "what_family_shows": res.get("family_reading"),
                       "where_to_look": res.get("where_to_look")})


# ---- Mode 2: enzyme pocket viewer + candidate-substrate discovery (per-enzyme, on demand) ----
class _RawCollector:
    """Captures a worker's result WITHOUT serializing — for intermediate steps that feed another
    core function expecting raw Claim objects (e.g. BLAST hits → candidate_substrates)."""
    def __init__(self):
        self.result = None
    def set_progress(self, *_a, **_k):
        pass
    def set_result(self, v):
        self.result = v
    def fail(self, msg):
        raise RuntimeError(str(msg))


def _run_raw(worker):
    c = _RawCollector(); worker(c); return c.result


def _enzyme_pocket_job(handle, acc):
    p = _run(lambda h: workers.enzyme_pocket_worker(h, acc)) or {}
    if p.get("err"):
        handle.set_result({"err": p["err"]}); return
    geo = p.get("geometry") or {}
    residues = [{**r, "tier": r.get("tier") or (r.get("residue") or {}).get("grounding") or "grounded"}
                for r in (p.get("residues") or [])]
    handle.set_result({"err": None, "accession": p.get("accession"), "tier": p.get("tier"),
                       "template_accession": p.get("template_accession") or p.get("accession"),
                       "note": p.get("note"), "residues": residues,
                       "volume": geo.get("volume"), "hydrophobicity": geo.get("hydrophobicity"),
                       "druggability": geo.get("druggability")})


def _mode2_discovery_job(handle, acc):
    handle.set_progress("Searching Swiss-Prot for the family…")
    bres = _run_raw(lambda h: workers.blast_branch_worker(h, acc)) or {}   # raw hits (Claim) for the core
    hits = bres.get("hits") or []
    handle.set_progress("Resolving native substrate + analogues…")
    res = _run(lambda h: workers.candidate_substrates_worker(h, acc, hits)) or {}
    p = res.get("payload")
    if res.get("err") or not p or not p.get("source"):
        handle.set_result({"err": res.get("err") or "No concrete substrate could be grounded for this enzyme.",
                           "native_smiles": None, "section1": [], "section2": []})
        return
    native = (p.get("native") or [{}])[0].get("smiles")
    from katalistseek.ui import size_delta_label

    def _analog(a):
        delta = a.get("delta") or {}
        smi = a.get("smiles")
        return {"name": a.get("name"), "label": _display_label(a.get("name"), smi),
                "smiles": smi, "coconut_url": a.get("coconut_url") or "#",
                "sim": round((delta.get("core_fraction") or 0) * 100),
                "mcs_smarts": delta.get("mcs_smarts") or "", "delta_label": size_delta_label(delta),
                "organisms": (a.get("organisms") or [])[:4], "grounded": bool(a.get("rhea_grounded")),
                "native_smiles": a.get("native_smiles") or native,
                "reactions": [{"rhea_id": r.get("rhea_id"), "equation": r.get("equation"),
                               "enzymes": [{"name": e.get("name"), "accession": e.get("accession"),
                                            "organism": e.get("organism")}
                                           for e in (r.get("enzymes") or [])][:6]}
                              for r in (a.get("rhea_reactions") or [])]}
    analogues = [_analog(a) for a in p.get("analogues", [])]
    handle.set_result({"err": None, "source": p.get("source"), "rhea_id": p.get("rhea_id"),
                       "enzyme_reaction_rhea": (p.get("enzyme_reaction") or {}).get("rhea_id"),
                       "native_smiles": native,
                       "section1": [a for a in analogues if a["grounded"]],
                       "section2": [a for a in analogues if not a["grounded"]]})


def _family_pockets_job(handle, seed):
    bres = _run_raw(lambda h: workers.blast_branch_worker(h, seed)) or {}
    hits = [_flat_hit(h) for h in (bres.get("hits") or [])]
    fam = _family_members(hits, seed)
    members = [{"accession": seed, "protein_name": None, "organism": "(seed)", "is_seed": True}] + \
              [{**m, "is_seed": False} for m in fam["members"]]
    handle.set_result({"members": _run(lambda h: workers.family_pockets_worker(h, members))})


def _pocket_rank_job(handle, analog_smiles, native_smiles, member_rows, backend):
    engine = backend  # backend is already the concrete engine (_resolve_backend resolved it upstream)
    handle.set_result(_run(lambda h: workers.pocket_rank_worker(h, analog_smiles, native_smiles, member_rows, engine)))


def _measure_geometry(pk):
    """Best-effort fpocket geometry on a resolved Pocket, so the page shows measured volume /
    hydrophobicity / druggability (Streamlit's Mode-1 pocket view omits these; the HTML surfaces
    them). Non-fatal: no cavity / no fpocket / fetch error -> geometry stays absent (shown as '—').
    Mirrors the discovery + Mode-2 geometry pass. THE ONE RULE holds — descriptors are measured."""
    from katalistseek.core.pocket import resolve_pocket_geometry
    from katalistseek.clients.alphafold import fetch_prediction, fetch_structure
    try:
        pred = fetch_prediction(pk.accession)
        pdb_url = pred.get("pdb_url")
        return resolve_pocket_geometry(pk, fetch_structure(pdb_url)) if pdb_url else pk
    except Exception:
        return pk


def _pocket_view(pk_dict, ec=None, protein_name=None, members=None, template_accession=None):
    """Reshape one serialized Pocket (already _normalize_claims'd) into the frontend's pocket-section
    shape: residue tiers + top-level geometry numbers + the structure provenance (UniProt accession
    URL + AlphaFold model link) the page shows above the residue table."""
    geo = pk_dict.get("geometry") or {}
    residues = [{**r, "tier": r.get("tier") or (r.get("residue") or {}).get("grounding") or "grounded"}
                for r in (pk_dict.get("residues") or [])]
    struct = pk_dict.get("structure") if isinstance(pk_dict.get("structure"), dict) else {}
    sprov = (struct or {}).get("provenance") or {}
    acc = template_accession or pk_dict.get("template_accession") or pk_dict.get("accession")
    return {"ec": ec, "protein_name": protein_name, "members": members,
            "template_accession": acc,
            "accession": pk_dict.get("accession"),
            "accession_url": f"https://www.uniprot.org/uniprotkb/{acc}/entry" if acc else None,
            "structure_url": sprov.get("url"), "structure_record": sprov.get("record_id"),
            "pocket": {**pk_dict, "residues": residues,
                       "volume": geo.get("volume"), "hydrophobicity": geo.get("hydrophobicity"),
                       "druggability": geo.get("druggability")}}


def _pocket_job(handle, cands):
    from katalistseek.core.pocket import resolve_representative_pockets
    from katalistseek.serialize import pocket_to_dict
    out = []
    for g in resolve_representative_pockets(cands) or []:
        pk = _measure_geometry(g["pocket"])
        pk_dict = _normalize_claims(pocket_to_dict(pk))
        out.append(_pocket_view(pk_dict, ec=g.get("ec"), protein_name=g.get("protein_name"),
                                members=g.get("members"),
                                template_accession=g.get("template_accession")))
    handle.set_result(out)


def _single_pocket_job(handle, acc, protein_name=None):
    """Resolve ONE accession's pocket (with geometry) into the same section shape as a Mode-1 EC
    group — powers the 'build a pocket for a closely-related homologue' button."""
    from katalistseek.core.pocket import resolve_pocket
    from katalistseek.serialize import pocket_to_dict
    pk = _measure_geometry(resolve_pocket(acc))
    pk_dict = _normalize_claims(pocket_to_dict(pk))
    handle.set_result(_pocket_view(pk_dict, protein_name=protein_name))


# Deterministic gate → (label, hex-colour). The gate only ever DEMOTES to incompatible or leaves
# 'uncertain'; it never claims compatible (a positional check can't confirm compatibility). So
# 'uncertain' reads as an honest "possible — needs confirmation". Mirrors views/discovery._DET_BADGE.
_DISC_DET_BADGE = {"compatible": ("reaction-compatible", "#1a7f37"),
                   "incompatible": ("reaction-incompatible", "#b35900"),
                   "uncertain": ("possible — needs confirmation", "#57606a")}
_DISC_COMPAT_ORDER = {"compatible": 0, "uncertain": 1, "incompatible": 2}


def _formula(smiles):
    """RDKit molecular formula for a grounded SMILES (e.g. 'C15H12O5'); None if unparseable. Used
    for the name → formula → SMILES display fallback, so a card never shows a bare SMILES when a
    tidier label exists. Computing a formula from an already-grounded structure invents no id."""
    if not smiles:
        return None
    try:
        from rdkit import Chem
        from rdkit.Chem import rdMolDescriptors
        m = Chem.MolFromSmiles(smiles)
        return rdMolDescriptors.CalcMolFormula(m) if m is not None else None
    except Exception:
        return None


import re
_INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{9,10}-[A-Z]$")   # e.g. CRBYNQCDRNZCNX-UHFFFAOYSA-N


def _display_label(name, smiles):
    """Human label for a molecule: real name → chemical formula → SMILES. A COCONUT 'name' that is
    actually an InChIKey (no trivial name on record) is treated as absent, so the card shows the
    tidier formula instead of an opaque hash. Formula is computed from the grounded SMILES."""
    n = (name or "").strip()
    if n and not _INCHIKEY_RE.match(n):
        return n
    return _formula(smiles) or smiles or n or "(unnamed)"


def _reaction_ec(reaction):
    """(ec_value, from_enzyme): prefer the Rhea reaction-level EC; when absent, fall back to the
    consensus EC among the reaction's grounded UniProt enzymes (reviewed first). from_enzyme flags
    the fallback. Ports views/discovery._reaction_ec_display — every EC came from a live call."""
    from collections import Counter
    ec_val = _acc_str(reaction.get("ec"))
    if ec_val:
        return ec_val, False

    def _tally(pool):
        c = Counter()
        for e in pool:
            v = _acc_str(e.get("ec"))
            if v:
                c[v] += 1
        return c

    enzymes = reaction.get("enzymes") or []
    counts = _tally([e for e in enzymes if e.get("reviewed")]) or _tally(enzymes)
    if not counts:
        return None, False
    return counts.most_common(1)[0][0], True


def _enz_list(enzymes, cap=8):
    """[{name, accession, url}] for a reaction's grounded enzymes, capped. Accession → UniProt link."""
    out = []
    for e in (enzymes or [])[:cap]:
        acc = _acc_str(e.get("accession"))
        if not acc:
            continue
        out.append({"name": _clean_name(e.get("protein_name")) or None, "accession": acc,
                    "url": f"https://www.uniprot.org/uniprotkb/{acc}/entry"})
    return out


def _prod_reaction(pr):
    """Product-side reaction view (analog IS the product — could it yield the target instead?):
    deterministic verdict badge + EC + native substrate + enzymes. `can_reason` gates the
    precursor/opinion buttons (a reaction whose substrate IS the target, or with no resolvable
    substrate, has nothing to reason about)."""
    ec_val, from_enz = _reaction_ec(pr)
    if pr.get("substrate_is_target"):
        det_label, det_color = "consumes the target", "#1f77b4"
    else:
        det_label, det_color = _DISC_DET_BADGE.get(pr.get("signal_verdict"), _DISC_DET_BADGE["uncertain"])
    sub = pr.get("substrate_smiles")
    return {"rhea_id": pr.get("rhea_id"), "equation": pr.get("equation"),
            "substrate_smiles": sub, "substrate_is_target": bool(pr.get("substrate_is_target")),
            "det_label": det_label, "det_color": det_color,
            "ec": ec_val, "ec_from_enzyme": from_enz, "enzymes": _enz_list(pr.get("enzymes")),
            "note": pr.get("note") if not pr.get("substrate_is_target") else None,
            "can_reason": bool(sub) and not pr.get("substrate_is_target")}


def _sub_reaction(sr):
    """Substrate-side reaction view (analog IS the substrate — Route B): drawn analog → main product,
    EC + enzymes. No reasoning buttons yet (deeper reasoning is future work)."""
    ec_val, from_enz = _reaction_ec(sr)
    return {"rhea_id": sr.get("rhea_id"), "equation": sr.get("equation"),
            "product_smiles": sr.get("product_smiles"),
            "ec": ec_val, "ec_from_enzyme": from_enz, "enzymes": _enz_list(sr.get("enzymes"))}


def _discovery_job(handle, target, max_analogues):
    from katalistseek.ui import size_delta_label   # "+1 O -2 C" style heavy-atom delta
    res = _run(lambda h: workers.discovery_survey_worker(h, target, max_analogues)) or {}
    if res.get("error"):
        handle.set_result({"refused": True, "message": res["error"], "section1": [], "section2": [],
                           "target_smiles": target})
        return

    def _label(c):
        return _display_label(c.get("analog_name"), c.get("analog_smiles"))

    def _card(c):
        delta = c.get("delta") or {}
        smi = c.get("analog_smiles")
        prov = (c.get("analog") or {}).get("provenance") or {}
        # product reactions ordered by the deterministic verdict (compatible first) so credible
        # reactions surface — mirrors the Streamlit ordering.
        prs = sorted(c.get("product_reactions") or [],
                     key=lambda r: _DISC_COMPAT_ORDER.get(r.get("signal_verdict"), 1))
        return {"analog_name": c.get("analog_name") or smi or "(unnamed)",
                "analog_label": _label(c), "analog_smiles": smi,
                "analog_url": prov.get("url") or "#", "core_fraction": c.get("core_fraction"),
                "delta_label": size_delta_label(delta), "mcs_smarts": delta.get("mcs_smarts") or "",
                "oligomer": bool((c.get("oligomer") or {}).get("drop")),
                "product_reactions": [_prod_reaction(pr) for pr in prs],
                "substrate_reactions": [_sub_reaction(sr) for sr in (c.get("substrate_reactions") or [])]}

    def _tile(c):
        smi = c.get("analog_smiles")
        prov = (c.get("analog") or {}).get("provenance") or {}
        return {"analog_name": _label(c), "analog_url": prov.get("url") or "#",
                "analog_smiles": smi, "core_fraction": c.get("core_fraction")}

    handle.set_result({"refused": res.get("refused", False), "message": res.get("message", ""),
                       "target_smiles": target,
                       "section1": [_card(c) for c in (res.get("section1") or [])],
                       "section2": [_tile(c) for c in (res.get("section2") or [])]})


def _discovery_reason_job(handle, kind, sub, analog, target, backend):
    """One on-demand per-reaction reasoning step: 'precursor' (grounded retro — does the required
    precursor exist in COCONUT?) or 'opinion' (model's reaction-compatibility read). Advisory only;
    failure-safe inside the worker. backend is already the concrete engine (_resolve_backend
    resolved it upstream: 'ollama' or 'anthropic')."""
    engine = backend
    if kind == "precursor":
        handle.set_result(_run(lambda h: workers.discovery_precursor_worker(h, sub, analog, target, engine)))
    else:
        handle.set_result(_run(lambda h: workers.discovery_reaction_opinion_worker(h, sub, analog, target, engine)))


# ----------------------------------------------------------------------------- sync: resolve + Mode 1
@router.post("/resolve", response_model=ResolveResponse)
def resolve(req: NameRequest):
    raw = modes.run_mode1(req.name.strip(), smiles=req.smiles, label=req.label)               # CORE: grounded resolve + gate
    d = _normalize_claims(dossier_to_dict(raw))
    d["natural_signal"] = _natural_signal(d.get("natural_signal"))
    return {k: d.get(k) for k in
            ("target", "grounded", "message", "smiles", "natural_signal", "np_note")}


@router.post("/mode1/run", response_model=Mode1Response)
def mode1_run(req: NameRequest):
    raw = modes.run_mode1(req.name.strip(), smiles=req.smiles, label=req.label)               # CORE
    d = _normalize_claims(dossier_to_dict(raw))           # full dossier shape
    d["natural_signal"] = _natural_signal(d.get("natural_signal"))
    return d


# ----------------------------------------------------------------------------- jobs: create + poll
@router.get("/jobs/{job_id}", response_model=JobStatus)
def job_status(job_id: str):
    job = registry.get(job_id)
    if not job:
        raise HTTPException(404, detail="unknown job_id")
    return job.to_dict()


@router.post("/jobs/rank", response_model=JobCreated)
def rank(req: ReasonRequest, uid: str = Depends(require_quota("rank"))):
    raw = modes.run_mode1(req.name.strip(), smiles=req.smiles, label=req.label)               # CORE: re-ground (cheap; cached by http layer)
    backend = _resolve_backend(req.backend)
    job_id = registry.start(
        "rank",
        lambda update: _rank_job(_Handle(update), raw, backend))   # CORE via wrapper (tier -> contract vocab)
    return {"job_id": job_id}


@router.post("/jobs/pocket", response_model=JobCreated)
def pocket(req: NameRequest):
    raw = modes.run_mode1(req.name.strip(), smiles=req.smiles, label=req.label)               # CORE
    cands = raw.get("candidates")
    if not cands:
        raise HTTPException(400, detail="no grounded candidates for this target")
    job_id = registry.start(
        "pocket",
        lambda update: _pocket_job(_Handle(update), cands))        # CORE via wrapper (geometry + tiers)
    return {"job_id": job_id}


@router.post("/jobs/pocket-homolog", response_model=JobCreated)
def pocket_homolog(body: dict):
    """Build the SAME pocket section (residues + 3D + measured geometry) for one closely-related
    homologue accession — the 'related homologues' button on the Mode-1 pocket page. CORE via
    `_single_pocket_job` (resolve_pocket + best-effort fpocket)."""
    acc = body.get("accession")
    if not acc:
        raise HTTPException(400, detail="accession required")
    return {"job_id": registry.start(
        "pocket_homolog", lambda u: _single_pocket_job(_Handle(u), acc, body.get("protein_name")))}


# ----------------------------------------------------------------------------- jobs: Mode 2 (per enzyme)
@router.post("/jobs/enzyme-pocket", response_model=JobCreated)
def enzyme_pocket(body: dict):
    acc = body.get("accession")
    if not acc:
        raise HTTPException(400, detail="accession required")
    return {"job_id": registry.start("enzyme_pocket", lambda u: _enzyme_pocket_job(_Handle(u), acc))}


@router.post("/jobs/mode2-discovery", response_model=JobCreated)
def mode2_discovery(body: dict):
    acc = body.get("accession")
    if not acc:
        raise HTTPException(400, detail="accession required")
    return {"job_id": registry.start("mode2_discovery", lambda u: _mode2_discovery_job(_Handle(u), acc))}


@router.post("/jobs/family-pockets", response_model=JobCreated)
def family_pockets(body: dict):
    acc = body.get("accession")
    if not acc:
        raise HTTPException(400, detail="accession required")
    return {"job_id": registry.start("family_pockets", lambda u: _family_pockets_job(_Handle(u), acc))}


@router.post("/jobs/pocket-rank", response_model=JobCreated)
def pocket_rank(body: dict, uid: str = Depends(require_quota("pocketRank"))):
    analog = body.get("analog_smiles")
    rows = body.get("member_rows") or []
    if not analog or not rows:
        raise HTTPException(400, detail="analog_smiles and member_rows required")
    backend = _resolve_backend(body.get("backend"))
    native = body.get("native_smiles")
    return {"job_id": registry.start(
        "pocket_rank", lambda u: _pocket_rank_job(_Handle(u), analog, native, rows, backend))}


@router.post("/jobs/blast", response_model=JobCreated)
def blast(body: dict):
    """Homologue expansion for one seed. CORE: `blast_branch_worker(handle, seed)` returns the
    Swiss-Prot BLAST hits ({"hits", "err"}). The contract's `family` block (MSA-anchored conserved
    columns, pocket descriptors, substrate scope, interpretation) is assembled across several more
    workers (msa_worker / volume_batch_worker / substrate_scope_worker) by the Streamlit view — that
    composition is the remaining Homologues-page work, tracked as a placeholder (README 'open item').
    Returning hits now keeps the endpoint honest: real grounded homologues, family = not-yet."""
    seed = body.get("seed_accession")
    if not seed:
        raise HTTPException(400, detail="seed_accession required")
    job_id = registry.start(
        "blast",
        lambda update: _blast_job(_Handle(update), seed))   # CORE via wrapper (hits + family coherence)
    return {"job_id": job_id}


@router.post("/jobs/msa", response_model=JobCreated)
def msa(body: dict):
    seed, members = body.get("seed_accession"), body.get("members") or []
    if not seed or not members:
        raise HTTPException(400, detail="seed_accession and members required")
    return {"job_id": registry.start("msa", lambda u: _msa_job(_Handle(u), seed, members))}


@router.post("/jobs/volumes", response_model=JobCreated)
def volumes(body: dict):
    seed, members, msa_in = body.get("seed_accession"), body.get("members") or [], body.get("msa") or {}
    if not seed or not msa_in:
        raise HTTPException(400, detail="seed_accession and msa required")
    return {"job_id": registry.start("volumes", lambda u: _volumes_job(_Handle(u), seed, members, msa_in))}


@router.post("/jobs/substrate-scope", response_model=JobCreated)
def substrate_scope(body: dict):
    seed, members = body.get("seed_accession"), body.get("members") or []
    if not seed:
        raise HTTPException(400, detail="seed_accession required")
    return {"job_id": registry.start("substrate", lambda u: _substrate_job(_Handle(u), seed, members))}


@router.post("/jobs/domains", response_model=JobCreated)
def domains(body: dict):
    """Pfam domain architecture for one seed + its family members. Free grounded retrieval (InterPro)
    + deterministic comparison — no model, so no quota. Mirrors /jobs/msa's seed+members contract."""
    seed, members = body.get("seed_accession"), body.get("members") or []
    if not seed:
        raise HTTPException(400, detail="seed_accession required")
    return {"job_id": registry.start("domains", lambda u: _domains_job(_Handle(u), seed, members))}


@router.post("/jobs/pathway", response_model=JobCreated)
def pathway(body: dict):
    """Mode 3: the ordered pathway backbone for an enzyme or molecule seed. Free grounded
    retrieval (UniProt/Reactome/Rhea) — no model, so no quota. CORE: workers.pathway_worker via
    `_pathway_job` (same reshape pattern as /jobs/domains)."""
    accession, name, smiles = body.get("accession"), body.get("name"), body.get("smiles")
    if not (accession or name or smiles):
        raise HTTPException(400, detail="accession, name, or smiles required")
    return {"job_id": registry.start(
        "pathway", lambda u: _pathway_job(_Handle(u), accession=accession, name=name, smiles=smiles))}


@router.post("/jobs/interpretation", response_model=JobCreated)
def interpretation(body: dict, uid: str = Depends(require_quota("interpretation"))):
    rows = body.get("table_rows") or []
    if not rows:
        raise HTTPException(400, detail="table_rows required")
    backend = _resolve_backend(body.get("backend"))
    context = body.get("context") or {}
    return {"job_id": registry.start(
        "interpretation", lambda u: _interpretation_job(_Handle(u), backend, rows, context))}


@router.post("/jobs/discovery", response_model=JobCreated)
def discovery(req: ReasonRequest, max_analogues: int = 25):
    raw = modes.run_mode1(req.name.strip(), smiles=req.smiles, label=req.label)               # CORE
    smiles = raw.get("smiles")
    target = smiles.value if smiles else None
    if not target:
        raise HTTPException(400, detail="target structure not resolved")
    job_id = registry.start(
        "discovery",
        lambda update: _discovery_job(_Handle(update), target, max_analogues))  # CORE via wrapper
    return {"job_id": job_id}


@router.post("/jobs/discovery/reason", response_model=JobCreated)
def discovery_reason(body: dict, uid: str = Depends(require_quota("discoveryReason"))):
    """On-demand per-reaction reasoning for a discovery card. kind='precursor' grounds the required
    precursor (does it exist in COCONUT?); kind='opinion' asks the model whether the reaction could
    yield the target. Both are advisory HYPOTHESES. CORE workers via `_discovery_reason_job`."""
    kind = body.get("kind")
    sub = body.get("substrate_smiles")
    analog = body.get("analog_smiles")
    target = body.get("target_smiles")
    if kind not in ("precursor", "opinion") or not (sub and analog and target):
        raise HTTPException(400, detail="kind (precursor|opinion) + substrate/analog/target_smiles required")
    backend = _resolve_backend(body.get("backend"))
    return {"job_id": registry.start(
        f"discovery_{kind}",
        lambda u: _discovery_reason_job(_Handle(u), kind, sub, analog, target, backend))}


# ----------------------------------------------------------------------------- sync: enzyme (Mode 2)
@router.get("/enzyme/search")
def enzyme_search(q: str = Query(..., min_length=1)):
    acc = uniprot.resolve_accession(q)                    # CORE: accession fast-path
    if acc:
        s = uniprot.entry_summary(acc) or {}
        return {"candidates": [{
            "accession": {"value": s.get("accession", acc), "grounding": "grounded"},
            "protein_name": s.get("protein_name"),
            "ec": {"value": s.get("ec"), "grounding": "grounded"} if s.get("ec") else None,
            "organism": s.get("organism"), "reviewed": s.get("reviewed")}]}
    # search_enzymes returns raw Claim OBJECTS nested in dicts — serialize them to plain dicts
    # first (dossier_to_dict handles Claim/Provenance), then rename label -> grounding.
    return {"candidates": _normalize_claims(dossier_to_dict(uniprot.search_enzymes(q)))}   # CORE


@router.get("/enzyme/{accession}")
def enzyme_dossier(accession: str):
    s = uniprot.entry_summary(accession)                  # CORE
    if not s:
        raise HTTPException(404, detail="enzyme not found")
    # Is the enzyme's own reaction drawable? (concrete SMILES on both sides, or an EC representative.)
    # The frontend uses this flag to decide whether to embed /depict/enzyme-reaction — CORE call.
    from katalistseek.core.mode2_discovery import enzyme_reaction_drawable
    er = enzyme_reaction_drawable(accession)
    drawing = {"rhea_id": er.get("rhea_id"), "representative": bool(er.get("representative")),
               "ec": er.get("ec")} if er else None
    return {**s, "reactions": uniprot.catalytic_reactions(accession), "reaction_drawing": drawing}   # CORE


# ----------------------------------------------------------------------------- sync: literature + guide + cache
@router.get("/literature")
def literature(q: str = Query(...), keywords: str = "", patents: bool = False):
    # CORE: europepmc.search(term, *, narrow=…, patents=…) — narrow/patents are keyword-only.
    from katalistseek.clients import europepmc
    data = europepmc.search(q, narrow=keywords, patents=patents)
    results = [{**r, "open_access": r.get("is_open_access", False)} for r in data.get("results", [])]
    return {"total": data.get("hit_count", 0), "results": results}


_SVG_HEADERS = {"Cache-Control": "public, max-age=86400"}   # structures are immutable


@router.get("/depict/molecule")
def depict_molecule(smiles: str = Query(..., min_length=1), w: int = 320, h: int = 240,
                    mcs: str = ""):
    # `mcs` (a shared-core SMARTS) highlights the structural delta — the heavy atoms OUTSIDE the
    # core — so analog and target can be read side-by-side and the difference is obvious. CORE.
    highlight = None
    if mcs:
        from katalistseek.chem import delta_highlight_atoms
        highlight = delta_highlight_atoms(smiles, mcs)
    svg = _depict.molecule_svg(smiles, w, h, highlight_atoms=highlight)
    if svg is None:
        raise HTTPException(400, detail="unparseable SMILES")
    return Response(content=svg, media_type="image/svg+xml", headers=_SVG_HEADERS)


@router.get("/depict/reaction-core")
def depict_reaction_core(reactant: str = Query(..., min_length=1),
                         product: str = Query(..., min_length=1), w: int = 460, h: int = 190):
    # The "core" transformation reactant -> product, cofactors omitted (e.g. native substrate ->
    # analog). Both SMILES are already grounded (Rhea participant / COCONUT analog), so drawing them
    # invents nothing — THE ONE RULE holds.
    svg = _depict.reaction_svg([reactant], [product], w, h)
    if svg is None:
        raise HTTPException(400, detail="unparseable reaction SMILES")
    return Response(content=svg, media_type="image/svg+xml", headers=_SVG_HEADERS)


@router.get("/depict/enzyme-reaction")
def depict_enzyme_reaction(accession: str = Query(..., min_length=1), w: int = 480, h: int = 200):
    # The enzyme's own reaction, drawn from grounded Rhea participants (or an EC representative). CORE.
    from katalistseek.core.mode2_discovery import enzyme_reaction_drawable
    er = enzyme_reaction_drawable(accession)
    if not er:
        raise HTTPException(404, detail="no drawable reaction for this enzyme")
    svg = _depict.reaction_svg(er.get("reactant_smiles") or [], er.get("product_smiles") or [], w, h)
    if svg is None:
        raise HTTPException(404, detail="reaction not drawable")
    return Response(content=svg, media_type="image/svg+xml", headers=_SVG_HEADERS)


@router.get("/depict/reaction")
def depict_reaction(rhea_id: str = Query(...), w: int = 560, h: int = 220):
    # CORE: grounded participant SMILES from ChEBI via the core depiction module.
    from katalistseek.depict import reaction_depiction
    dep = reaction_depiction(str(rhea_id).split(":")[-1])
    svg = _depict.reaction_svg(dep.get("reactant_smiles", []), dep.get("product_smiles", []), w, h)
    if svg is None:
        raise HTTPException(404, detail="no drawable structure for this reaction")
    return Response(content=svg, media_type="image/svg+xml", headers=_SVG_HEADERS)


@router.get("/guide")
def guide():
    from katalistseek import guide as g                   # CORE: pure-data module
    return {"tagline": g.TAGLINE, "one_rule": g.ONE_RULE, "sources": g.SOURCES,
            "pages": g.PAGES, "badges": g.BADGES}


@router.get("/cache", response_model=CacheStatus)
def cache_status():
    return ks_http.cache_status()                         # CORE: {"entries", "bytes"}


@router.delete("/cache", response_model=CacheStatus)
def cache_clear():
    ks_http.clear_http_cache()                            # CORE
    return ks_http.cache_status()


@router.get("/me/quota")
def me_quota(claims: dict = Depends(require_user), store=Depends(get_quota_store)):
    """Per-user remaining reasoning allowance. Free to call once signed in."""
    return {"limit": LIMIT, "usage": store.usage(claims["uid"])}


@router.post("/feedback")
def feedback(body: dict):
    """Anonymous-or-signed-in user feedback -> Firestore `feedback` collection (Admin SDK). Open
    (no auth) so signed-out users can send too; the client forwards its signed-in email if any."""
    text = (body.get("text") or "").strip()
    if not text:
        raise HTTPException(400, detail="feedback text required")
    from .auth import record_feedback
    stored = record_feedback(text, body.get("email"), body.get("page"))
    return {"ok": True, "stored": stored}


# ----------------------------------------------------------------------------- job-handle shim
class _Handle:
    """Adapts the katalistseek workers' JobHandle interface (ui_jobs.JobHandle) onto the web
    JobRegistry's `update` callback. The real workers call exactly two methods:
        handle.set_progress(done: int, total: int)   -> a human progress label
        handle.set_result(value)                       -> the job payload (Claim-normalized here)
    `fail(msg)` exists on the Streamlit handle but no worker calls it (they encode errors into the
    result payload, e.g. {"err": …}); we implement it defensively as a loud raise so the registry's
    run-wrapper flips the job to status='error' rather than swallowing it."""
    def __init__(self, update):
        self._update = update

    def set_progress(self, done, total=None):
        self._update(progress=f"{done}/{total}" if total else str(done))

    def set_result(self, value):
        # dossier_to_dict serializes any raw Claim/Provenance OBJECTS a worker left in the payload
        # (e.g. blast hits) to plain dicts; _normalize_claims then renames label -> grounding.
        # Idempotent on already-serialized dicts, so safe for every worker.
        self._update(result=_normalize_claims(dossier_to_dict(value)))

    def fail(self, msg):
        raise RuntimeError(str(msg))
