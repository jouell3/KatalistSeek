"""Local Rhea/ChEBI index: replaces the per-analog UniChem SMILES->ChEBI bottleneck
with an instant local {connectivity-block -> [ChEBI ids]} lookup built once, offline,
from Rhea's bulk `rhea-chebi-smiles.tsv` (ChEBI participants of curated reactions).
Every id is grounded in the downloaded bulk file and carries Rhea-release provenance
(THE ONE RULE). A block present => the molecule is a Rhea participant => grounded."""
from __future__ import annotations
from .coconut import _connectivity_block


def _parse_chebi_smiles(text: str) -> tuple[dict[str, list[str]], int]:
    """Parse `rhea-chebi-smiles.tsv` text (tab-separated `CHEBI:<id>\\t<SMILES>`, no
    header) into ({connectivity_block: sorted-unique [CHEBI ids]}, n_skipped). Rows whose
    SMILES RDKit cannot parse (or that yield an empty connectivity block) are skipped and
    counted -- never guessed. Lines without a tab are malformed structure and ignored (not
    counted as unparseable SMILES)."""
    blocks: dict[str, set[str]] = {}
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
    return {b: sorted(ids) for b, ids in blocks.items()}, n_skipped
