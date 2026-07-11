"""Pure family-coherence gate + MSA-column math. No I/O, no provenance imports.

The gate is THE ONE RULE applied to *comparisons*: an MSA of distant fold-relatives
(identity in the ~25% twilight zone) is unreliable, so a family alignment and a
per-ortholog pocket comparison built on it would be noise. We only proceed when a
coherent ortholog family exists — decided deterministically from the BLAST
identity column, no model, no MSA."""
from __future__ import annotations

MIN_FAMILY_IDENTITY = 50.0   # identity-to-seed floor for a family member (%)
MIN_FAMILY_MEMBERS = 6       # non-seed members >= floor needed to open the gate
FAMILY_TOP_N = 15            # cap on members carried into the MSA / fpocket batch
POPOVER_WINDOW = 3           # residues shown either side of each pocket column


def _nonseed(hits, seed_accession):
    return [h for h in (hits or []) if h.get("accession") != seed_accession]


def _ident(h):
    v = h.get("identity")
    return float(v) if v is not None else 0.0


def family_is_coherent(hits, seed_accession, *, min_id=MIN_FAMILY_IDENTITY,
                       min_members=MIN_FAMILY_MEMBERS) -> bool:
    """True when >= min_members non-seed hits are each >= min_id% identical to the
    seed. Excludes the seed by ACCESSION (not by identity == 100) so a genuinely
    100%-identical ortholog still counts."""
    strong = [h for h in _nonseed(hits, seed_accession) if _ident(h) >= min_id]
    return len(strong) >= min_members


def family_members(hits, seed_accession, *, min_id=MIN_FAMILY_IDENTITY,
                   top_n=FAMILY_TOP_N) -> list:
    """Non-seed hits >= min_id%, sorted by identity desc, truncated to top_n."""
    strong = [h for h in _nonseed(hits, seed_accession) if _ident(h) >= min_id]
    strong.sort(key=_ident, reverse=True)
    return strong[:top_n]


def best_nonseed_identity(hits, seed_accession) -> float:
    """Highest identity among non-seed hits (0.0 if none) — for the gate-shut caption."""
    others = _nonseed(hits, seed_accession)
    return max((_ident(h) for h in others), default=0.0)


def columns_for_positions(seed_aligned, positions) -> dict:
    """1-based ungapped seed residue position -> 0-based alignment column."""
    want = set(positions)
    cols, ungapped = {}, 0
    for col, ch in enumerate(seed_aligned):
        if ch != "-":
            ungapped += 1
            if ungapped in want:
                cols[ungapped] = col
    return cols


def residues_at_columns(member_aligned, cols) -> dict:
    """For each 0-based column in `cols`: (member 1-based residue pos, aa) if the
    member has a residue there, else (None, '-') when it aligns to a gap."""
    colset = set(cols)
    out, pos = {}, 0
    for col, ch in enumerate(member_aligned):
        if col in colset:
            out[col] = (pos + 1, ch) if ch != "-" else (None, "-")
        if ch != "-":
            pos += 1
    return out


def window(aligned_seqs, center_col, w=POPOVER_WINDOW) -> dict:
    """Slice [center_col-w, center_col+w] (clamped) from every aligned sequence."""
    lo = max(0, center_col - w)
    hi = center_col + w + 1
    return {k: v[lo:hi] for k, v in aligned_seqs.items()}
