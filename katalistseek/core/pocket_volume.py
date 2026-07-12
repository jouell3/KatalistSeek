"""Measure a candidate ortholog's pocket at the seed's binding site transferred
through the MSA. Reuses core.pocket.resolve_pocket_geometry (which picks the fpocket
cavity with maximum overlap against the anchor residues), so C uses the SAME anchoring
logic as the seed. No reasoning — measurement only. THE ONE RULE: descriptors are
computed geometry, honest skip when nothing anchors."""
from __future__ import annotations
from types import SimpleNamespace
from .pocket import Pocket, resolve_pocket_geometry


def anchored_descriptors(member_pdb_text, transferred_positions, *, accession="", runner=None) -> dict:
    """PocketGeometry.to_dict() (+ n_anchor) for the cavity overlapping the transferred
    binding site, or {"skipped": reason}. `runner` is the injectable fpocket seam."""
    positions = [p for p in (transferred_positions or []) if p is not None]
    if not positions:
        return {"skipped": "no pocket residues mapped through the alignment (all gaps)"}
    residues = [SimpleNamespace(position=p) for p in positions]
    pocket = Pocket(accession=accession, tier="homology", residues=residues,
                    structure=None, template_accession=None, note="")
    resolved = resolve_pocket_geometry(pocket, member_pdb_text, runner=runner)
    if resolved.geometry is None:
        return {"skipped": (resolved.note or "no cavity at the transferred pocket").strip()}
    return {**resolved.geometry.to_dict(), "n_anchor": len(positions)}
