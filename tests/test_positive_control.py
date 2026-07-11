from katalistseek.core import discovery as D
from katalistseek.core.discovery import TransferVerdict, _apply_positive_control
from katalistseek.provenance import Claim, Provenance

_PROV = Provenance("Rhea", "r", "https://rhea.example/x", "2026-07-11T00:00:00Z")

def _verdict(conf="high"):
    return TransferVerdict("plausible", conf, "r", "feat", "CCO",
                           Claim("CCO", "grounded", _PROV),
                           Claim("plausible", "inferred", None), {"model": "fake"})

def test_control_fail_caps_confidence_to_low():
    v = _verdict("high")
    capped = _apply_positive_control(v, {"fits": False, "rationale": "S does not fit"})
    assert capped.confidence == "low"
    assert capped.positive_control["fits"] is False
    assert "positive control" in capped.pocket_features.lower()

def test_control_pass_keeps_confidence():
    v = _verdict("high")
    kept = _apply_positive_control(v, {"fits": True, "rationale": "S fits"})
    assert kept.confidence == "high"
    assert kept.positive_control["fits"] is True

def test_control_none_leaves_verdict_untouched():
    v = _verdict("medium")
    out = _apply_positive_control(v, None)
    assert out.confidence == "medium"
    assert out.positive_control is None
