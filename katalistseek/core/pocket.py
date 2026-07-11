"""Fit-discrimination retrieval: pocket residues per accession, tier-labelled.

Tier 1 grounded (UniProt annotations) -> Tier 2 inferred-by-homology (a
characterized template's residues transferred via gemmi global alignment).
Tier 3 (geometric cavity detection) is a deferred seam (see the design spec).

THE ONE RULE: every surfaced residue is a Claim carrying its provenance;
nothing here originates from model recall."""
from __future__ import annotations
from collections import OrderedDict
import dataclasses
from dataclasses import dataclass
import gemmi
import httpx
from ..provenance import Claim, Provenance, now_iso
from ..clients.alphafold import fetch_prediction, fetch_structure
from ..clients.uniprot import binding_residues
from ..clients.fpocket import run_fpocket

# Empirical cutoffs — calibrate against CHI/TT5 with the live tests.
_MIN_IDENTITY = 0.30   # homology-transfer floor (identical fraction over aligned cols)
_LOW_PLDDT = 70.0      # per-residue AlphaFold confidence flag


@dataclass(frozen=True)
class PocketResidue:
    position: int          # 1-based, in THIS accession's numbering
    amino_acid: str        # one-letter, from the entry's sequence
    role: str              # "binding" | "catalytic" | "site"
    plddt: float | None    # AlphaFold per-residue confidence; None if unavailable
    residue: Claim         # value=position; label grounded|inferred; provenance handle

    def to_dict(self) -> dict:
        return {"position": self.position, "amino_acid": self.amino_acid,
                "role": self.role, "plddt": self.plddt, "residue": self.residue.to_dict()}


@dataclass(frozen=True)
class PocketGeometry:
    volume: float            # Å³
    hydrophobicity: float
    polarity: float
    polar_sasa: float        # Å²
    apolar_sasa: float       # Å²
    druggability: float
    n_lining_residues: int
    residue_overlap: int     # grounded residues contained in the anchored cavity
    geometry: Claim          # value=summary, label="grounded", fpocket-computed provenance

    def to_dict(self) -> dict:
        return {"volume": self.volume, "hydrophobicity": self.hydrophobicity,
                "polarity": self.polarity, "polar_sasa": self.polar_sasa,
                "apolar_sasa": self.apolar_sasa, "druggability": self.druggability,
                "n_lining_residues": self.n_lining_residues,
                "residue_overlap": self.residue_overlap, "geometry": self.geometry.to_dict()}


@dataclass(frozen=True)
class Pocket:
    accession: str
    tier: str                       # "grounded" | "homology" | "none"
    residues: list                  # list[PocketResidue]
    structure: Claim | None         # AlphaFold model handle (grounded) or None
    template_accession: str | None  # set only for the homology tier
    note: str                       # human-readable provenance / status summary
    geometry: "PocketGeometry | None" = None

    def to_dict(self) -> dict:
        return {"accession": self.accession, "tier": self.tier,
                "template_accession": self.template_accession, "note": self.note,
                "structure": self.structure.to_dict() if self.structure else None,
                "residues": [r.to_dict() for r in self.residues],
                "geometry": self.geometry.to_dict() if self.geometry else None}


def _plddt_by_position(cif_text: str) -> dict:
    """Residue seqid -> per-residue pLDDT (AlphaFold stores it as the B-factor)."""
    st = gemmi.read_structure_string(cif_text)
    chain = st[0][0]
    return {res.seqid.num: res[0].b_iso for res in chain}


def _transfer_positions(template_seq: str, target_seq: str,
                        template_positions: list) -> tuple:
    """Map template residue positions onto target numbering via global alignment.

    Returns (mapping template_pos->target_pos, identity fraction 0..1). Template
    positions that align to a gap in the target are omitted — we never invent a
    target residue that isn't there."""
    if not template_seq or not target_seq:
        return {}, 0.0
    aln = gemmi.align_string_sequences(list(template_seq), list(target_seq), [])
    identity = aln.calculate_identity() / 100.0
    gapped_t, _match, gapped_q = aln.formatted(template_seq, target_seq).splitlines()
    want = set(template_positions)
    ti = qi = 0
    mapping: dict = {}
    for tc, qc in zip(gapped_t, gapped_q):
        if tc != "-":
            ti += 1
        if qc != "-":
            qi += 1
        if tc != "-" and qc != "-" and ti in want:
            mapping[ti] = qi
    return mapping, identity


def _residue(pos: int, role: str, seq: str, plddt_map: dict, claim: Claim) -> PocketResidue:
    """Construct one PocketResidue from position, role, and grounded provenance claim."""
    aa = seq[pos - 1] if seq and 0 < pos <= len(seq) else "?"
    return PocketResidue(pos, aa, role, plddt_map.get(pos), claim)


def _note(tier: str, accession: str, template: str | None,
          residues: list, identity: float | None = None) -> str:
    """Human-readable provenance summary. Flags low-confidence (pLDDT<70) residues."""
    low = [r.position for r in residues if r.plddt is not None and r.plddt < _LOW_PLDDT]
    if tier == "grounded":
        head = f"{len(residues)} grounded UniProt pocket residue(s) for {accession}."
    else:
        ident_str = f"{identity:.0%}" if identity is not None else "unknown"
        head = (f"{len(residues)} residue(s) inferred by homology to {template} "
                f"(identity {ident_str}).")
    if low:
        head += f" AlphaFold-uncertain (pLDDT<{_LOW_PLDDT:.0f}) at {low}."
    return head


def select_template(accession: str, candidates: list | None) -> str | None:
    """Default homology-template heuristic: the best annotated same-EC candidate
    (matching EC first, then reviewed). Returns an accession or None.

    Reasoning-injection seam — this is the same pattern as BLAST seed selection:
    a deterministic default now, replaceable by a Claude-reasoned selector later,
    with user override via the explicit `template` argument to resolve_pocket."""
    if not candidates:
        return None
    target_ec = None
    for c in candidates:
        if c["accession"].value == accession:
            target_ec = c.get("ec").value if c.get("ec") else None
            break
    others = [c for c in candidates if c["accession"].value != accession]
    if not others:
        return None

    def rank(c):
        ec = c.get("ec").value if c.get("ec") else None
        return (target_ec is not None and ec == target_ec, bool(c.get("reviewed")))

    others.sort(key=rank, reverse=True)
    return others[0]["accession"].value


def resolve_pocket(accession: str, template: str | None = None,
                   candidates: list | None = None,
                   client: httpx.Client | None = None) -> Pocket:
    """Resolve pocket residues for one accession through the tier cascade.

    Tier 1: grounded UniProt annotations. Tier 2: homology transfer from a
    characterized template. Returns a Pocket with tier="none" and an honest
    note when nothing grounds."""
    pred = fetch_prediction(accession, client=client)
    if "error" in pred:
        return Pocket(accession, "none", [], None, None, f"no structure: {pred['error']}")
    structure = pred["structure"]
    target_seq = pred.get("sequence") or ""
    plddt = _plddt_by_position(fetch_structure(pred["cif_url"], client=client))

    # Tier 1 — grounded annotations on this entry.
    anno = binding_residues(accession, client=client)
    if anno:
        residues = [_residue(a["position"], a["role"], target_seq, plddt, a["residue"])
                    for a in anno]
        return Pocket(accession, "grounded", residues, structure, None,
                      _note("grounded", accession, None, residues))

    # Tier 2 — homology transfer from a characterized template.
    tacc = template or select_template(accession, candidates)
    if not tacc:
        return Pocket(accession, "none", [], structure, None,
                      "no UniProt annotations and no template; enable geometric "
                      "exploration (Tier 3) to propose a pocket.")
    tpred = fetch_prediction(tacc, client=client)
    if "error" in tpred:
        return Pocket(accession, "none", [], structure, None,
                      f"no template structure ({tacc}): {tpred['error']}")
    tanno = binding_residues(tacc, client=client)
    if not tanno:
        return Pocket(accession, "none", [], structure, tacc,
                      f"template {tacc} has no annotated residues to transfer.")
    mapping, identity = _transfer_positions(
        tpred.get("sequence") or "", target_seq, [a["position"] for a in tanno])
    if identity < _MIN_IDENTITY or not mapping:
        return Pocket(accession, "none", [], structure, tacc,
                      f"homology to {tacc} too weak (identity {identity:.0%}); "
                      "refusing to transfer a pocket. Enable Tier 3 to explore.")
    tprov = tanno[0]["residue"].provenance   # template's UniProt provenance
    residues = []
    for a in tanno:
        qpos = mapping.get(a["position"])
        if qpos is None:
            continue   # template residue fell in a target deletion — honestly dropped
        residues.append(_residue(qpos, a["role"], target_seq, plddt,
                                 Claim(qpos, "inferred", tprov)))
    if not residues:
        return Pocket(accession, "none", [], structure, tacc,
                      f"template {tacc} aligned but all its annotated positions fall in "
                      "target gaps; no residues to transfer. Enable Tier 3 to explore.")
    return Pocket(accession, "homology", residues, structure, tacc,
                  _note("homology", accession, tacc, residues, identity))


def resolve_pocket_geometry(pocket: Pocket, cif_text: str, *, runner=None) -> Pocket:
    """Attach measured fpocket geometry to a resolved pocket, anchored on its grounded
    binding residues. No grounded residues, no cavities, or zero overlap -> geometry stays
    None with an honest note (never guesses which cavity is the active site)."""
    grounded = {r.position for r in pocket.residues}
    if not grounded:
        return pocket   # tier 'none' or no annotated residues -> nothing to anchor to
    cavities = run_fpocket(cif_text, runner=runner)
    if not cavities:
        return dataclasses.replace(
            pocket, note=pocket.note + " Geometry unavailable (fpocket found no cavity or is not installed).")
    best = max(cavities, key=lambda c: len(grounded & c.lining_positions))
    overlap = len(grounded & best.lining_positions)
    if overlap < 1:
        return dataclasses.replace(
            pocket, note=pocket.note + " fpocket detected no cavity at the grounded binding residues.")
    d = best.descriptors
    def g(k): return float(d.get(k, 0.0))
    summary = (f"vol={g('volume'):.0f}Å³ hydrophobicity={g('hydrophobicity'):.0f} "
               f"polarity={g('polarity'):.0f} druggability={g('druggability'):.2f} "
               f"anchored {overlap}/{len(grounded)} grounded residues")
    prov = Provenance("fpocket 4.2.3 (computed)", pocket.accession,
                      pocket.structure.provenance.url if pocket.structure else None, now_iso())
    geom = PocketGeometry(
        volume=g("volume"), hydrophobicity=g("hydrophobicity"), polarity=g("polarity"),
        polar_sasa=g("polar_sasa"), apolar_sasa=g("apolar_sasa"), druggability=g("druggability"),
        n_lining_residues=len(best.lining_positions), residue_overlap=overlap,
        geometry=Claim(summary, "grounded", prov))
    return dataclasses.replace(pocket, geometry=geom)


def group_candidates_by_ec(candidates) -> list:
    """Group RAW mode-1 candidates by EC. Representative = first reviewed, else first.
    Reasoning-injection seam: a later LLM step can replace EC/representative selection."""
    groups = OrderedDict()
    for c in candidates or []:
        ec_claim = c.get("ec") if c.get("ec") is not None else c.get("reaction_ec")
        ec = ec_claim.value if ec_claim is not None else None
        groups.setdefault(ec or "(no EC)", []).append(c)
    out = []
    for ec, members in groups.items():
        rep = next((m for m in members if m.get("reviewed")), members[0])
        out.append({"ec": ec, "representative": rep["accession"].value, "members": members})
    return out


def resolve_representative_pockets(candidates, *, client=None, resolver=None) -> list:
    """Resolve ONE representative pocket per EC class (not per candidate). Headless —
    the pocket fetch job worker wraps this. `resolver` defaults to resolve_pocket."""
    resolver = resolver or resolve_pocket
    out = []
    for g in group_candidates_by_ec(candidates):
        rep_acc = g["representative"]
        rep = next(m for m in g["members"] if m["accession"].value == rep_acc)
        pocket = resolver(rep_acc, client=client)
        out.append({
            "ec": g["ec"], "representative": rep_acc,
            "protein_name": rep.get("protein_name"),
            # the documented Rhea reaction string (grounded) — carried through so the reasoned
            # card can show it, letting a scientist judge the transformation themselves.
            "reaction_equation": rep.get("reaction_equation"),
            "members": [{"accession": m["accession"].value,
                         "protein_name": m.get("protein_name"),
                         "reviewed": bool(m.get("reviewed"))} for m in g["members"]],
            "pocket": pocket,
        })
    return out
