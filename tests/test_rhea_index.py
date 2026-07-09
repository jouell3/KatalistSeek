from katalistseek.clients.rhea_index import _parse_chebi_smiles


def test_parse_groups_chebi_ids_by_connectivity_block():
    # Two rows are the same molecule (naringenin neutral vs. a redundant duplicate id) ->
    # they share a connectivity block and must collapse into one block with both ChEBI ids.
    text = (
        "CHEBI:17846\tO=C1C[C@@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21\n"
        "CHEBI:99999\tO=C1C[C@H](c2ccc(O)cc2)Oc2cc(O)cc(O)c21\n"  # enantiomer -> same block
        "CHEBI:15377\tO\n"                                          # water -> its own block
    )
    blocks, n_skipped = _parse_chebi_smiles(text)
    assert n_skipped == 0
    # naringenin + its stereo-variant land in ONE block, sorted & deduped:
    naringenin_blocks = [b for b, ids in blocks.items() if "CHEBI:17846" in ids]
    assert len(naringenin_blocks) == 1
    assert blocks[naringenin_blocks[0]] == ["CHEBI:17846", "CHEBI:99999"]
    # water is a distinct block:
    assert any(ids == ["CHEBI:15377"] for ids in blocks.values())


def test_parse_skips_unparseable_smiles_rows():
    text = (
        "CHEBI:1\tO\n"
        "CHEBI:2\t*\n"                 # polymer wildcard -> RDKit MolFromSmiles is None
        "CHEBI:3\tnot-a-smiles!!\n"    # junk -> None
    )
    blocks, n_skipped = _parse_chebi_smiles(text)
    assert n_skipped == 2
    assert sum(len(ids) for ids in blocks.values()) == 1  # only water survived


def test_parse_ignores_blank_and_malformed_lines():
    text = "CHEBI:1\tO\n\nCHEBI_no_tab_here\n   \n"
    blocks, n_skipped = _parse_chebi_smiles(text)
    assert sum(len(ids) for ids in blocks.values()) == 1
    assert n_skipped == 0  # a line with no tab is malformed, not an unparseable SMILES
