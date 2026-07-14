"""Transfer the ONE characterized reference's grounded pocket residues onto every family
member through a Clustal-Omega MSA, then measure each member's fpocket geometry at the
anchored cavity. Reuses the shipped anchoring (columns_for_positions / residues_at_columns)
and anchored_descriptors verbatim. n_anchor (how many reference residues landed on a real
member residue) is the coverage the gate sweep uses. THE ONE RULE: reference residues come
from a live resolve_pocket, never hardcoded."""
from __future__ import annotations
import time
from katalistseek.clients import uniprot, clustalo
from katalistseek.core import msa
from katalistseek.core.pocket import resolve_pocket
from katalistseek.core.pocket_volume import anchored_descriptors

_MSA_POLL_SECONDS = 3
_MSA_MAX_POLLS = 120


def _descriptors_or_none(d):
    """Classify an anchored_descriptors() return. It yields {"skipped": reason} when no cavity
    anchors (a truthy dict!) and {**geometry, "n_anchor"} on success. Downstream treats
    `descriptors is None` as the honest-skip signal, so a skip MUST become None here — otherwise
    a cavity-less pocket leaks through as if measured (and crashes the prompt builder on the
    missing 'volume' key)."""
    if not d or "skipped" in d:
        return None
    return d


def resolve_reference(query, *, client=None):
    cands = uniprot.search_enzymes(query, client=client) or []
    for c in cands:
        acc = c["accession"].value if hasattr(c.get("accession"), "value") else c.get("accession")
        if not acc:
            continue
        pk = resolve_pocket(acc, client=client)
        positions = [r.position for r in getattr(pk, "residues", [])]
        if positions:
            return acc, positions
    raise RuntimeError(f"no grounded pocket residues for reference query {query!r} — cannot anchor")


def _run_msa(id_to_seq, *, client=None):
    fasta = "".join(f">{sid}\n{seq}\n" for sid, seq in id_to_seq.items())
    job = clustalo.submit_msa(fasta, client=client)
    for _ in range(_MSA_MAX_POLLS):
        if clustalo.msa_status(job, client=client) == "FINISHED":
            return clustalo.parse_clustal(clustalo.fetch_alignment(job, client=client))
        time.sleep(_MSA_POLL_SECONDS)
    raise RuntimeError(f"Clustal-Omega job {job} did not finish in time")


def build_pocket_rows(dataset, structures, reference_acc, reference_positions, *, client=None) -> list:
    members = {eid: v for eid, v in structures.items() if v and v.get("sequence")}   # structured members w/ an AF seq
    ref_seq = _reference_sequence(reference_acc, client=client)
    id_to_seq = {"__ref__": ref_seq}
    # MSA the ALPHAFOLD model sequences (UniProt numbering) — NOT dataset.enzymes[eid] — so the
    # transferred residue positions match each member's PDB numbering used by anchored_descriptors.
    id_to_seq.update({eid: v["sequence"] for eid, v in members.items()})
    aligned = _run_msa(id_to_seq, client=client)
    cols = msa.columns_for_positions(aligned["__ref__"], reference_positions)   # {pos: col}
    colset = list(cols.values())
    rows = []
    for i, (eid, v) in enumerate(members.items()):
        at = msa.residues_at_columns(aligned[eid], colset)          # {col: (pos|None, aa)}
        transferred = [pos for (pos, aa) in at.values() if pos is not None]
        desc, note = None, ""
        if transferred:
            try:
                d = anchored_descriptors(v["pdb_text"], transferred, accession=v["accession"])
                desc = _descriptors_or_none(d)
                if desc is None:
                    note = d.get("skipped", "no cavity at anchored residues") if isinstance(d, dict) else "no cavity at anchored residues"
            except Exception as e:
                note = f"descriptor failure ({type(e).__name__})"
        else:
            note = "no reference residue anchored"
        rows.append({"enzyme_id": eid, "index": i, "accession": v["accession"],
                     "n_anchor": len(transferred), "descriptors": desc, "note": note})
    return rows


def _reference_sequence(reference_acc, *, client=None):
    from katalistseek.clients import alphafold
    pred = alphafold.fetch_prediction(reference_acc, client=client)
    if not pred.get("error") and pred.get("sequence"):
        return pred["sequence"]
    raise RuntimeError(f"could not fetch reference sequence for {reference_acc}")
