import pytest
from katalistseek.provenance import Provenance, Claim, now_iso, LABELS


def _prov():
    return Provenance("PubChem", "CID:99999", "https://example.test/99999", now_iso())


def test_now_iso_is_nonempty_string():
    assert isinstance(now_iso(), str) and now_iso()


def test_grounded_claim_requires_provenance():
    with pytest.raises(ValueError):
        Claim(value="CCO", label="grounded", provenance=None)


def test_grounded_claim_with_provenance_ok():
    c = Claim(value="CCO", label="grounded", provenance=_prov())
    assert c.value == "CCO"
    assert c.label == "grounded"
    assert c.provenance.source == "PubChem"


def test_inferred_and_unknown_allow_no_provenance():
    assert Claim(value="CCO", label="inferred").provenance is None
    assert Claim(value="CCO", label="unknown").provenance is None


def test_invalid_label_raises():
    with pytest.raises(ValueError):
        Claim(value="CCO", label="made-up", provenance=_prov())


def test_labels_constant():
    assert LABELS == ("grounded", "inferred", "unknown")
