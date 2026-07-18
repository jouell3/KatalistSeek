from katalistseek.views.homologues import _domain_member_set, _domain_flag_text, _seed_caption


def test_member_set_excludes_seed_and_caps_at_15_by_identity():
    norm = [{"accession": "SEED", "identity": 100.0}]
    norm += [{"accession": f"M{i}", "identity": float(i)} for i in range(20)]
    out = _domain_member_set(norm, "SEED")
    assert len(out) == 15
    assert all(m["accession"] != "SEED" for m in out)
    # highest identity first
    assert out[0]["accession"] == "M19"
    assert out[-1]["accession"] == "M5"


def test_member_set_tolerates_missing_identity():
    norm = [{"accession": "A", "identity": None}, {"accession": "B", "identity": 40.0}]
    out = _domain_member_set(norm, "SEED")
    assert [m["accession"] for m in out] == ["B", "A"]   # None sorts as 0, last


def test_flag_text_identical_and_seed_are_blank():
    assert _domain_flag_text({"verdict": "identical"}) == ""
    assert _domain_flag_text({"verdict": "seed"}) == ""


def test_flag_text_missing_and_extra():
    txt = _domain_flag_text({"verdict": "differs", "missing": ["PFB"], "extra": ["PFC"]})
    assert "lacks PFB" in txt and "has additional PFC" in txt


def test_flag_text_rearranged():
    assert _domain_flag_text({"verdict": "rearranged", "missing": [], "extra": []}) \
        == "domain order/count differs"


def test_flag_text_retrieval_failed():
    assert _domain_flag_text({"verdict": "retrieval_failed"}) == "retrieval failed"


def test_flag_text_no_seed_baseline_is_blank():
    """No baseline to compare against — nothing to flag."""
    assert _domain_flag_text({"verdict": "no_seed_baseline"}) == ""


def test_seed_caption_none_row():
    """No seed row => nothing to display."""
    kind, text = _seed_caption(None)
    assert kind == "ok" and text == ""


def test_seed_caption_fetch_error():
    """Seed's InterPro fetch FAILED => retrieval failure, not 'no domains'."""
    seed_row = {"error": "transport error: 503", "domains": []}
    kind, text = _seed_caption(seed_row)
    assert kind == "error"
    assert "retrieval failure" in text
    assert "503" in text


def test_seed_caption_no_domains_grounded():
    """Seed fetch succeeded (error=None) but has no domains => grounded empty."""
    seed_row = {"error": None, "domains": []}
    kind, text = _seed_caption(seed_row)
    assert kind == "empty"
    assert "no Pfam domains" in text


def test_seed_caption_has_domains():
    """Seed fetch succeeded and has domains => nothing to caption."""
    seed_row = {"error": None, "domains": [{"pfam_acc": "PF00001"}]}
    kind, text = _seed_caption(seed_row)
    assert kind == "ok" and text == ""
