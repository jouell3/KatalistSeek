from katalistseek.model import POCKET_RANK_TOOL


def test_pocket_rank_tool_shape():
    assert POCKET_RANK_TOOL["name"] == "rank_pocket_fit"
    props = POCKET_RANK_TOOL["input_schema"]["properties"]
    assert "rankings" in props and "reasoning" in props
    item = props["rankings"]["items"]["properties"]
    assert set(("index", "score", "rationale")).issubset(item)
    assert item["score"]["minimum"] == 1 and item["score"]["maximum"] == 5
    assert POCKET_RANK_TOOL["input_schema"]["required"] == ["rankings"]
    # name-blind: no identifier field in the item schema
    assert not ({"accession", "ec", "protein", "residue"} & set(item))
