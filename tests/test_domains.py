from katalistseek.core.domains import architecture_signature, compare_to_seed


def _d(*accs):
    return [{"pfam_acc": a, "name": a, "start": i * 100, "end": i * 100 + 50}
            for i, a in enumerate(accs)]


def test_signature_is_ordered_accession_tuple():
    assert architecture_signature(_d("PFA", "PFB")) == ("PFA", "PFB")
    assert architecture_signature([]) == ()


def test_identical_architecture():
    assert compare_to_seed(_d("PFA", "PFB"), _d("PFA", "PFB")) == {
        "verdict": "identical", "missing": [], "extra": []}


def test_member_missing_a_domain():
    out = compare_to_seed(_d("PFA", "PFB"), _d("PFA"))
    assert out == {"verdict": "differs", "missing": ["PFB"], "extra": []}


def test_member_has_extra_domain():
    out = compare_to_seed(_d("PFA"), _d("PFA", "PFB"))
    assert out == {"verdict": "differs", "missing": [], "extra": ["PFB"]}


def test_member_both_missing_and_extra():
    out = compare_to_seed(_d("PFA", "PFB"), _d("PFA", "PFC"))
    assert out == {"verdict": "differs", "missing": ["PFB"], "extra": ["PFC"]}


def test_same_set_different_order_is_rearranged():
    out = compare_to_seed(_d("PFA", "PFB"), _d("PFB", "PFA"))
    assert out == {"verdict": "rearranged", "missing": [], "extra": []}


def test_same_set_different_count_is_rearranged():
    out = compare_to_seed(_d("PFA", "PFA", "PFB"), _d("PFA", "PFB"))
    assert out == {"verdict": "rearranged", "missing": [], "extra": []}


def test_both_empty_is_identical():
    assert compare_to_seed([], []) == {"verdict": "identical", "missing": [], "extra": []}


def test_empty_seed_member_has_domains_differs():
    out = compare_to_seed([], _d("PFA"))
    assert out == {"verdict": "differs", "missing": [], "extra": ["PFA"]}


def test_empty_member_seed_has_domains_differs():
    out = compare_to_seed(_d("PFA"), [])
    assert out == {"verdict": "differs", "missing": ["PFA"], "extra": []}
