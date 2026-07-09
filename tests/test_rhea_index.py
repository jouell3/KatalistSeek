import json
import httpx
from katalistseek.clients import rhea_index
from katalistseek.clients.rhea_index import _parse_chebi_smiles


def test_parse_groups_chebi_ids_by_connectivity_block():
    # Two rows are the same molecule (naringenin neutral vs. a redundant duplicate id) ->
    # they share a connectivity block and must collapse into one block with both ChEBI ids.
    text = (
        "CHEBI:17846\tO=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21\n"
        "CHEBI:99999\tO=C1C[C@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21\n"  # enantiomer -> same block
        "CHEBI:15377\tO\n"                                          # water -> its own block
    )
    blocks, chebi_smiles, n_skipped = _parse_chebi_smiles(text)
    assert n_skipped == 0
    # naringenin + its stereo-variant land in ONE block, sorted & deduped:
    naringenin_blocks = [b for b, ids in blocks.items() if "CHEBI:17846" in ids]
    assert len(naringenin_blocks) == 1
    assert blocks[naringenin_blocks[0]] == ["CHEBI:17846", "CHEBI:99999"]
    # water is a distinct block:
    assert any(ids == ["CHEBI:15377"] for ids in blocks.values())
    # reverse map: each parseable ChEBI id resolves to its (first-seen) SMILES
    assert chebi_smiles["CHEBI:17846"] == "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"
    assert chebi_smiles["CHEBI:15377"] == "O"


def test_parse_skips_unparseable_smiles_rows():
    text = (
        "CHEBI:1\tO\n"
        "CHEBI:2\t*\n"                 # polymer wildcard -> RDKit MolFromSmiles is None
        "CHEBI:3\tnot-a-smiles!!\n"    # junk -> None
    )
    blocks, chebi_smiles, n_skipped = _parse_chebi_smiles(text)
    assert n_skipped == 2
    assert sum(len(ids) for ids in blocks.values()) == 1  # only water survived
    assert chebi_smiles == {"CHEBI:1": "O"}   # only the parseable row is stored


def test_parse_ignores_blank_and_malformed_lines():
    text = "CHEBI:1\tO\n\nCHEBI_no_tab_here\n   \n"
    blocks, chebi_smiles, n_skipped = _parse_chebi_smiles(text)
    assert sum(len(ids) for ids in blocks.values()) == 1
    assert n_skipped == 0  # a line with no tab is malformed, not an unparseable SMILES


def _fake_downloads(handler):
    """Route the bulk-tsv and release-properties URLs to canned responses."""
    return httpx.Client(transport=httpx.MockTransport(handler))


def _handler(req):
    if req.url.path.endswith("rhea-chebi-smiles.tsv"):
        return httpx.Response(200, text=(
            "CHEBI:17846\tO=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21\n"
            "CHEBI:15377\tO\n"
            "CHEBI:2\t*\n"  # unparseable -> skipped
        ))
    if req.url.path.endswith("rhea-release.properties"):
        return httpx.Response(200, text="rhea.release.number=141\nrhea.release.date=2026-06-10\n")
    return httpx.Response(404)


def test_build_index_writes_cache_with_provenance(tmp_path):
    dest = tmp_path / "idx.json"
    idx = rhea_index.build_index(client=_fake_downloads(_handler), dest=dest)
    # provenance stamped from the live-downloaded release, not recalled:
    assert idx["provenance"]["source"] == "Rhea"
    assert idx["provenance"]["record_id"] == "Rhea:release-141"
    assert idx["provenance"]["url"] == rhea_index._BULK_URL
    assert idx["release"] == {"number": "141", "date": "2026-06-10"}
    assert idx["n_rows"] == 2 and idx["n_skipped"] == 1
    # written to disk and identical to the returned dict:
    assert dest.exists()
    assert json.loads(dest.read_text()) == idx
    # naringenin resolvable through its block:
    assert any("CHEBI:17846" in ids for ids in idx["blocks"].values())


def test_build_index_fails_loud_on_download_error(tmp_path):
    def boom(req):
        return httpx.Response(503)
    dest = tmp_path / "idx.json"
    try:
        rhea_index.build_index(client=_fake_downloads(boom), dest=dest)
        assert False, "expected build_index to raise on download failure"
    except httpx.HTTPStatusError:
        pass
    assert not dest.exists()  # no partial/guessed index written


def test_parse_release_reads_key_values():
    out = rhea_index._parse_release("rhea.release.number=141\nrhea.release.date=2026-06-10\n")
    assert out == {"number": "141", "date": "2026-06-10"}


from katalistseek.provenance import Provenance


def _built_index(tmp_path):
    return rhea_index.build_index(client=_fake_downloads(_handler), dest=tmp_path / "idx.json")


def test_load_index_roundtrips_and_missing_is_none(tmp_path):
    dest = tmp_path / "idx.json"
    built = rhea_index.build_index(client=_fake_downloads(_handler), dest=dest)
    assert rhea_index.load_index(dest) == built
    assert rhea_index.load_index(tmp_path / "does-not-exist.json") is None


def test_resolve_local_hit_is_grounded_with_provenance(tmp_path):
    idx = _built_index(tmp_path)
    # query naringenin by a DIFFERENT stereo form -> same connectivity block -> hit
    out = rhea_index.resolve_local("O=C1C[C@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21", idx)
    assert out["grounded"] is True
    assert "CHEBI:17846" in out["chebi_ids"]
    assert isinstance(out["provenance"], Provenance)
    assert out["provenance"].source == "Rhea"
    assert out["provenance"].record_id == "Rhea:release-141"


def test_resolve_local_miss_is_ungrounded_no_provenance(tmp_path):
    idx = _built_index(tmp_path)
    out = rhea_index.resolve_local("CCCCCCCCCCCCCCCC", idx)  # hexadecane, not in index
    assert out == {"chebi_ids": [], "grounded": False, "provenance": None}


def test_resolve_local_unparseable_smiles_is_ungrounded(tmp_path):
    idx = _built_index(tmp_path)
    out = rhea_index.resolve_local("not-a-smiles!!", idx)
    assert out == {"chebi_ids": [], "grounded": False, "provenance": None}


def test_build_index_stores_chebi_smiles_reverse_map(tmp_path):
    idx = rhea_index.build_index(client=_fake_downloads(_handler), dest=tmp_path / "idx.json")
    assert idx["chebi_smiles"]["CHEBI:17846"] == "O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21"
    assert idx["chebi_smiles"]["CHEBI:15377"] == "O"
    assert "CHEBI:2" not in idx["chebi_smiles"]   # unparseable row excluded


def test_smiles_for_chebi_hit_and_miss(tmp_path):
    idx = rhea_index.build_index(client=_fake_downloads(_handler), dest=tmp_path / "idx.json")
    assert rhea_index.smiles_for_chebi("CHEBI:15377", idx) == "O"
    assert rhea_index.smiles_for_chebi("CHEBI:absent", idx) is None
    assert rhea_index.smiles_for_chebi("CHEBI:15377", {}) is None   # unbuilt/old cache -> None


import pytest


@pytest.mark.live
def test_live_real_index_grounds_naringenin(tmp_path):
    """Download the REAL Rhea bulk file and prove the index resolves naringenin as a
    grounded Rhea participant. CHEBI:17846 is the validation anchor -- verified present
    in the freshly downloaded file, NOT recalled as tool output. Also guards against
    silent Rhea format drift on future releases."""
    idx = rhea_index.build_index(dest=tmp_path / "live-idx.json")
    assert idx["release"]["number"]  # a real release number was parsed
    assert idx["n_rows"] > 10_000     # sanity: full participant set, not a truncated fetch
    out = rhea_index.resolve_local("O=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21", idx)
    assert out["grounded"] is True
    assert "CHEBI:17846" in out["chebi_ids"]
    assert out["provenance"].source == "Rhea"
