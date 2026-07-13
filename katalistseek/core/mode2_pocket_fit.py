"""Mode-2 family pocket-fit ranking (the moat): resolve each family member's measured pocket
geometry, then reason comparatively about which member's pocket is most likely to accept a
candidate analogue. Grounded descriptors + one indexed LLM call; the model emits no identifiers."""
from __future__ import annotations
from .pocket import resolve_pocket, resolve_pocket_geometry
from ..clients.alphafold import fetch_prediction, fetch_structure


def resolve_family_pocket_descriptors(members, *, client=None) -> list[dict]:
    """For each member {accession, protein_name, organism, is_seed}, resolve its OWN grounded pocket
    and measured fpocket geometry. Returns one row per member with descriptors (PocketGeometry.to_dict)
    or None + an honest note when nothing grounds. `index` is assigned here and is how the model's
    scores map back to a member (the model never emits an accession). No network beyond the cached
    AlphaFold fetches; never raises for a single member."""
    rows = []
    for i, m in enumerate(members):
        acc = m["accession"]
        base = {"index": i, "accession": acc, "protein_name": m.get("protein_name"),
                "organism": m.get("organism"), "is_seed": bool(m.get("is_seed")),
                "descriptors": None, "note": None}
        try:
            pk = resolve_pocket(acc, client=client)
            if not getattr(pk, "residues", None):
                base["note"] = (getattr(pk, "note", None) or "no grounded pocket residues")
                rows.append(base); continue
            pred = fetch_prediction(acc, client=client)
            pdb_url = pred.get("pdb_url") if not pred.get("error") else None
            if not pdb_url:
                base["note"] = "no AlphaFold structure"
                rows.append(base); continue
            geom = resolve_pocket_geometry(pk, fetch_structure(pdb_url, client=client))
            if getattr(geom, "geometry", None) is not None:
                base["descriptors"] = geom.geometry.to_dict()
            else:
                base["note"] = (getattr(geom, "note", None) or "no measurable cavity at the pocket")
        except Exception as e:
            base["note"] = f"pocket resolution failed ({type(e).__name__})"
        rows.append(base)
    return rows
