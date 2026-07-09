"""Local Rhea/ChEBI index: replaces the per-analog UniChem SMILES->ChEBI bottleneck
with an instant local {connectivity-block -> [ChEBI ids]} lookup built once, offline,
from Rhea's bulk `rhea-chebi-smiles.tsv` (ChEBI participants of curated reactions).
Every id is grounded in the downloaded bulk file and carries Rhea-release provenance
(THE ONE RULE). A block present => the molecule is a Rhea participant => grounded."""
from __future__ import annotations
from .coconut import _connectivity_block

import json
from pathlib import Path
import httpx
from ..http import get_text
from ..provenance import Provenance, now_iso

_BULK_URL = "https://ftp.expasy.org/databases/rhea/tsv/rhea-chebi-smiles.tsv"
_RELEASE_URL = "https://ftp.expasy.org/databases/rhea/rhea-release.properties"
# <repo>/data/rhea_chebi_index.json  (this file is katalistseek/clients/rhea_index.py)
INDEX_PATH = Path(__file__).resolve().parents[2] / "data" / "rhea_chebi_index.json"


def _parse_chebi_smiles(text: str) -> tuple[dict[str, list[str]], dict[str, str], int]:
    """Parse `rhea-chebi-smiles.tsv` text (tab-separated `CHEBI:<id>\\t<SMILES>`, no
    header) into ({connectivity_block: sorted-unique [CHEBI ids]}, {chebi_id: smiles},
    n_skipped). The reverse map keeps the first parseable SMILES seen per ChEBI id (the
    file is one SMILES per row). Rows whose SMILES RDKit cannot parse (or that yield an
    empty connectivity block) are skipped and counted -- never guessed. Lines without a tab
    are malformed structure and ignored (not counted as unparseable SMILES)."""
    blocks: dict[str, set[str]] = {}
    chebi_smiles: dict[str, str] = {}
    n_skipped = 0
    for line in text.splitlines():
        if "\t" not in line:
            continue
        chebi_id, smiles = line.split("\t", 1)
        chebi_id, smiles = chebi_id.strip(), smiles.strip()
        if not chebi_id.startswith("CHEBI:") or not smiles:
            continue
        block = _connectivity_block(smiles)
        if not block:
            n_skipped += 1
            continue
        blocks.setdefault(block, set()).add(chebi_id)
        chebi_smiles.setdefault(chebi_id, smiles)   # first parseable SMILES per id
    return {b: sorted(ids) for b, ids in blocks.items()}, chebi_smiles, n_skipped


def _parse_release(text: str) -> dict:
    """Parse Rhea `rhea-release.properties` (`k=v` lines) -> {number, date}."""
    kv = {}
    for line in text.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            kv[k.strip()] = v.strip()
    return {"number": kv.get("rhea.release.number", ""),
            "date": kv.get("rhea.release.date", "")}


def build_index(*, client: httpx.Client | None = None, dest: Path | None = None) -> dict:
    """Download the Rhea ChEBI-SMILES bulk file + release properties, build the
    {connectivity-block -> [ChEBI ids]} map, stamp Rhea-release provenance, and write
    the JSON cache to `dest` (default INDEX_PATH). Raises on any download failure --
    never writes a partial index."""
    dest = dest or INDEX_PATH
    release = _parse_release(get_text(_RELEASE_URL, timeout=60.0, client=client))
    tsv = get_text(_BULK_URL, timeout=120.0, client=client)
    blocks, chebi_smiles, n_skipped = _parse_chebi_smiles(tsv)
    prov = Provenance("Rhea", f"Rhea:release-{release['number']}", _BULK_URL, now_iso())
    index = {"provenance": prov.to_dict(), "release": release, "blocks": blocks,
             "chebi_smiles": chebi_smiles,
             "n_rows": sum(len(ids) for ids in blocks.values()), "n_skipped": n_skipped}
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(index))
    return index


def load_index(path: Path | None = None) -> dict | None:
    """Load the cached index JSON, or None if it hasn't been built yet."""
    path = path or INDEX_PATH
    if not path.exists():
        return None
    return json.loads(path.read_text())


def resolve_local(smiles: str, index: dict) -> dict:
    """Instant local resolve: query SMILES -> connectivity block -> ChEBI ids that are
    Rhea participants. grounded == the block is in the index. Empty result means
    'not resolvable locally' (caller may fall back to the live path) -- never a gate."""
    block = _connectivity_block(smiles)
    chebi_ids = index.get("blocks", {}).get(block, []) if block else []
    if not chebi_ids:
        return {"chebi_ids": [], "grounded": False, "provenance": None}
    return {"chebi_ids": chebi_ids, "grounded": True,
            "provenance": Provenance(**index["provenance"])}


def smiles_for_chebi(chebi_id: str, index: dict) -> str | None:
    """The SMILES for a ChEBI id from the cached Rhea bulk file, or None if absent
    (an unbuilt/old cache with no reverse map, or a generic ChEBI class with no concrete
    structure). THE ONE RULE: the string comes from the downloaded Rhea file, never recall."""
    return (index.get("chebi_smiles") or {}).get(chebi_id)


if __name__ == "__main__":  # build the on-disk cache: `python -m katalistseek.clients.rhea_index`
    idx = build_index()
    print(f"Rhea/ChEBI index built: release {idx['release']['number']} "
          f"({idx['release']['date']}), {idx['n_rows']} ChEBI ids in "
          f"{len(idx['blocks'])} blocks, {idx['n_skipped']} unparseable rows skipped "
          f"-> {INDEX_PATH}")
