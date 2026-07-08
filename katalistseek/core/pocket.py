"""Fit-discrimination retrieval: pocket residues per accession, tier-labelled.

Tier 1 grounded (UniProt annotations) -> Tier 2 inferred-by-homology (a
characterized template's residues transferred via gemmi global alignment).
Tier 3 (geometric cavity detection) is a deferred seam (see the design spec).

THE ONE RULE: every surfaced residue is a Claim carrying its provenance;
nothing here originates from model recall."""
from __future__ import annotations
from dataclasses import dataclass
import gemmi
import httpx
from ..provenance import Claim
from ..clients.alphafold import fetch_prediction, fetch_structure
from ..clients.uniprot import binding_residues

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


@dataclass(frozen=True)
class Pocket:
    accession: str
    tier: str                       # "grounded" | "homology" | "none"
    residues: list                  # list[PocketResidue]
    structure: Claim | None         # AlphaFold model handle (grounded) or None
    template_accession: str | None  # set only for the homology tier
    note: str                       # human-readable provenance / status summary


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


def resolve_pocket(accession: str, template: str | None = None,
                   candidates: list | None = None,
                   client: httpx.Client | None = None) -> Pocket:
    """Resolve pocket residues for one accession through the tier cascade.

    Tier 1: grounded UniProt annotations. Tier 2 (Task 5): homology transfer.
    Returns a Pocket with tier="none" and an honest note when nothing grounds."""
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

    # Tier 2 is added in Task 5; until then, stop honestly.
    return Pocket(accession, "none", [], structure, None,
                  "no UniProt annotations for this entry (homology tier pending).")
