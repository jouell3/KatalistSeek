from eval.pockets import _descriptors_or_none


def test_descriptors_or_none_treats_skipped_dict_as_honest_skip():
    # anchored_descriptors returns {"skipped": reason} (a TRUTHY dict) when no cavity anchors.
    # Downstream uses `descriptors is None` as the skip signal, so a skip MUST become None —
    # else a cavity-less pocket leaks through as if measured and crashes the prompt builder.
    assert _descriptors_or_none({"skipped": "no cavity at the transferred pocket"}) is None
    assert _descriptors_or_none({}) is None
    assert _descriptors_or_none(None) is None


def test_descriptors_or_none_passes_real_geometry_through():
    geom = {"volume": 500.0, "hydrophobicity": 10.0, "polarity": 5.0,
            "polar_sasa": 100.0, "apolar_sasa": 200.0, "druggability": 0.5, "n_anchor": 5}
    assert _descriptors_or_none(geom) is geom          # real descriptors pass through unchanged
