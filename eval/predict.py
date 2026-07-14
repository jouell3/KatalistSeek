"""Assemble the predicted score matrix by calling the SHIPPED reasoning unchanged:
rank_family_pocket_fit, once per substrate, over the family's measured pocket descriptors.
The LLM is injected so this is unit-testable with a fake; nothing here reimplements the
reasoning — index -> enzyme_id mapping and per-substrate iteration only."""
from __future__ import annotations
from katalistseek.core.mode2_pocket_fit import rank_family_pocket_fit


def predict_scores(dataset, pocket_rows, *, llm, native_context) -> dict:
    index_to_enzyme = {r["index"]: r["enzyme_id"] for r in pocket_rows}
    scores = {}
    for sub_idx, smiles in enumerate(dataset.substrates):
        result = rank_family_pocket_fit(smiles, native_context, pocket_rows, llm=llm)
        if not result.get("ok"):
            continue                              # honest: this substrate got no ranking
        for row in result["rows"]:
            eid = index_to_enzyme.get(row["index"])
            if eid is not None:
                scores[(eid, sub_idx)] = int(row["score"])
    return scores
