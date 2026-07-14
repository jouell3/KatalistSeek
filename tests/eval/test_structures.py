from eval.structures import load_seq_to_refseq


def test_load_seq_to_refseq_maps_sequence_to_wp_accession(tmp_path):
    p = tmp_path / "refseq.fasta"
    p.write_text(">WP_000000001.1_Some_organism\n"
                 "MAAAA\nKKKK\n"                       # sequence spans two lines -> joined
                 ">4KU5_Reference_pdb_entry\n"         # non-WP header -> skipped (no accession)
                 "MREF\n"
                 ">WP_000000002.1_Other_organism\n"
                 "MBBBB\n")
    m = load_seq_to_refseq(str(p))
    assert m == {"MAAAAKKKK": "WP_000000001.1", "MBBBB": "WP_000000002.1"}
    assert "MREF" not in m                             # PDB-named reference entry carries no WP_ acc
