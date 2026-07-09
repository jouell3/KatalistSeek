from katalistseek.ui import (draw_molecule, grounding_badge, natural_signal_badge,
                             claim_link_md, draw_reaction, pocket_tier_badge)


def test_draw_molecule_valid_returns_sized_image():
    img = draw_molecule("CCO")
    assert img is not None
    assert img.size == (320, 240)


def test_draw_molecule_invalid_returns_none():
    assert draw_molecule("not-a-smiles!!") is None


def test_grounding_badge_known_and_unknown():
    assert grounding_badge("rhea-reaction") == ("Rhea reaction", "#1a7f37")
    assert grounding_badge("ec") == ("via EC", "#bf8700")
    assert grounding_badge("weird")[0] == "weird"


def test_natural_signal_badge_variants():
    assert natural_signal_badge({"label": "natural"})[0] == "natural"
    assert natural_signal_badge({"label": "not-natural"})[0] == "not-natural"
    assert natural_signal_badge({"error": "down"})[0] == "signal unavailable"
    assert natural_signal_badge({})[0] == "unknown"


def test_claim_link_md():
    grounded = {"value": "X99999", "label": "grounded",
                "provenance": {"url": "https://x.test/X99999"}}
    assert claim_link_md(grounded) == "[X99999](https://x.test/X99999)"
    assert claim_link_md({"value": "x", "label": "inferred", "provenance": None}) == "x [inferred]"
    assert claim_link_md(None) == "-"


def test_draw_reaction_valid_returns_image():
    img = draw_reaction(["CCO"], ["CCC"])
    assert img is not None
    assert img.size[0] > 0 and img.size[1] > 0


def test_draw_reaction_empty_side_returns_none():
    assert draw_reaction([], ["CCC"]) is None
    assert draw_reaction(["CCO"], []) is None


def test_draw_reaction_bad_smiles_returns_none():
    # An unparseable participant SMILES must degrade to None, never raise.
    assert draw_reaction(["NOTSMILES"], ["CCC"]) is None


def test_pocket_tier_badge():
    assert pocket_tier_badge("grounded")[0] == "grounded"
    assert pocket_tier_badge("homology")[0].startswith("inferred")
    assert pocket_tier_badge("none")[0] == "no pocket"
    assert pocket_tier_badge("weird") == ("weird", "#57606a")


from katalistseek.ui import relevance_tier_badge


def test_relevance_tier_badge_covers_all_tiers_and_unknown():
    for tier in ("on_pathway_biosynthesis", "peripheral_modification",
                 "incidental_release", "unclear"):
        label, color = relevance_tier_badge(tier)
        assert isinstance(label, str) and label and color.startswith("#")
    # unknown tier degrades gracefully, never raises
    label, color = relevance_tier_badge("something_else")
    assert label and color.startswith("#")


from katalistseek.ui import transfer_feasibility_badge


def test_transfer_feasibility_badge_covers_enums_and_unknown():
    for f in ("plausible", "unlikely", "uncertain"):
        label, color = transfer_feasibility_badge(f)
        assert label and color.startswith("#")
    label, color = transfer_feasibility_badge("weird")
    assert label and color.startswith("#")


from katalistseek.ui import size_delta_label, headline_verdict, grounded_badge_text


def test_size_delta_label_gains_and_losses():
    # target adds one O; analog has an extra C removed going analog->target
    assert size_delta_label({"target_only": ["O"], "analogue_only": []}) == "+1 O"
    assert size_delta_label({"target_only": [], "analogue_only": ["O"]}) == "-1 O"
    assert size_delta_label({"target_only": ["O", "O"], "analogue_only": ["C"]}) == "+2 O -1 C"
    assert size_delta_label({"target_only": [], "analogue_only": []}) == "no heavy-atom change"


def test_headline_verdict_picks_best_and_colors():
    route = {"classes": [
        {"verdict": {"feasible": "unlikely", "confidence": "low"}},
        {"verdict": {"feasible": "plausible", "confidence": "high"}}]}
    assert headline_verdict(route) == ("plausible/high", "green")
    assert headline_verdict({"classes": [{"verdict": {"feasible": "uncertain", "confidence": "medium"}}]}) == ("uncertain/medium", "orange")
    assert headline_verdict({"classes": []}) == ("no verdict", "gray")
    assert headline_verdict({}) == ("pending", "gray")


def test_grounded_badge_text():
    assert grounded_badge_text({"producing": [{"rhea_id": "RHEA:1"}]}) == ("grounded", "green")
    assert grounded_badge_text({"producing": []}) == ("no producing reaction", "orange")
