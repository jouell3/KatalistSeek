"""Pure render helpers for the Streamlit UI. No Streamlit import here -- these are
testable functions that turn grounded dossier data into drawable / linkable form.
The core never imports this module; only app.py does."""
from __future__ import annotations
from collections import Counter
from rdkit import Chem
from rdkit.Chem import Draw, AllChem

_GROUNDING = {
    "rhea-reaction": ("Rhea reaction", "#1a7f37"),
    "ec": ("via EC", "#bf8700"),
}

_POCKET_TIER = {
    "grounded": ("grounded", "#1a7f37"),
    "homology": ("inferred — by homology", "#bf8700"),
    "none": ("no pocket", "#57606a"),
}


def draw_reaction(reactant_smiles, product_smiles, subimg=(300, 260)):
    """Compose a reaction image reactants >> products from participant SMILES.
    None if a side is empty or RDKit cannot build/render the reaction."""
    if not reactant_smiles or not product_smiles:
        return None
    rxn_smiles = ".".join(reactant_smiles) + ">>" + ".".join(product_smiles)
    try:
        rxn = AllChem.ReactionFromSmarts(rxn_smiles, useSmiles=True)
        if rxn is None:
            return None
        return Draw.ReactionToImage(rxn, subImgSize=subimg)
    except Exception:
        return None


def draw_molecule(smiles: str, size: tuple[int, int] = (320, 240)):
    """2D structure image from a SMILES, or None if RDKit cannot parse it."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    return Draw.MolToImage(mol, size=size)


def grounding_badge(grounding: str) -> tuple[str, str]:
    return _GROUNDING.get(grounding, (str(grounding), "#57606a"))


def pocket_tier_badge(tier: str) -> tuple[str, str]:
    return _POCKET_TIER.get(tier, (str(tier), "#57606a"))


def positive_control_badge(pc):
    """(text, color) for the native-substrate positive control; ('', '') when absent."""
    if not pc:
        return "", ""
    if pc.get("fits"):
        return "native substrate fits ✓", "green"
    return "control failed — fit not solid ⚠", "orange"


def natural_signal_badge(signal: dict) -> tuple[str, str]:
    if not isinstance(signal, dict):
        return ("unknown", "#57606a")
    if "error" in signal:
        return ("signal unavailable", "#cf222e")
    label = signal.get("label")
    if label == "natural":
        return ("natural", "#1a7f37")
    if label == "not-natural":
        return ("not-natural", "#57606a")
    return ("unknown", "#57606a")


_TIER_BADGES = {
    "on_pathway_biosynthesis": ("on-pathway biosynthesis", "#1a7f37"),
    "peripheral_modification": ("peripheral modification", "#9a6700"),
    "incidental_release": ("incidental release", "#b35900"),
    "unclear": ("unclear", "#57606a"),
}


def relevance_tier_badge(tier: str) -> tuple:
    """(label, color) for a relevance tier; unknown tiers degrade to a neutral badge."""
    return _TIER_BADGES.get(tier, (str(tier).replace("_", " "), "#57606a"))


_FEASIBLE_BADGES = {
    "plausible": ("plausible", "#1a7f37"),
    "uncertain": ("uncertain", "#9a6700"),
    "unlikely": ("unlikely", "#b35900"),
}


def transfer_feasibility_badge(feasible: str) -> tuple:
    """(label, color) for a transfer-feasibility verdict; unknown degrades to neutral."""
    return _FEASIBLE_BADGES.get(feasible, (str(feasible).replace("_", " "), "#57606a"))


def draw_molecule_highlighted(smiles: str, highlight_atoms, size: tuple[int, int] = (320, 240)):
    """2D structure with the given atom indices highlighted (the structural delta). None if unparseable."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    return Draw.MolToImage(mol, size=size, highlightAtoms=list(highlight_atoms or []))


def size_delta_label(delta: dict) -> str:
    """analog->target heavy-atom change: atoms the target gains (target_only) as +N SYM,
    atoms the analog loses (analogue_only) as -N SYM, grouped by symbol. Grounded in the
    computed MCS delta, not a fancy formula."""
    plus = Counter(delta.get("target_only") or [])
    minus = Counter(delta.get("analogue_only") or [])
    parts = [f"+{n} {sym}" for sym, n in sorted(plus.items())]
    parts += [f"-{n} {sym}" for sym, n in sorted(minus.items())]
    return " ".join(parts) or "no heavy-atom change"


_FEASIBLE_RANK = {"plausible": 0, "uncertain": 1, "unlikely": 2}
_FEASIBLE_COLOR = {"plausible": "green", "uncertain": "orange", "unlikely": "red"}


def headline_verdict(route: dict) -> tuple[str, str]:
    """(text, color_word) headline for a processed banner, from the best transfer verdict
    across the route's classes. 'pending' if not reasoned; 'no verdict' if reasoned but no
    class carries one."""
    if "classes" not in route:
        return ("pending", "gray")
    verdicts = [c["verdict"] for c in route.get("classes") or [] if c.get("verdict")]
    if not verdicts:
        return ("no verdict", "gray")
    best = min(verdicts, key=lambda v: _FEASIBLE_RANK.get(v.get("feasible"), 3))
    return (f"{best.get('feasible')}/{best.get('confidence')}",
            _FEASIBLE_COLOR.get(best.get("feasible"), "gray"))


def grounded_badge_text(route: dict) -> tuple[str, str]:
    """(text, color_word): whether a processed analog yielded a producing reaction."""
    return ("grounded", "green") if route.get("producing") else ("no producing reaction", "orange")


def claim_link_md(claim) -> str:
    """A serialized claim dict -> Markdown. [value](url) when grounded with a url,
    else 'value [label]'. '-' for None / non-dict."""
    if not isinstance(claim, dict):
        return "-"
    value = claim.get("value")
    prov = claim.get("provenance")
    if isinstance(prov, dict) and prov.get("url"):
        return f"[{value}]({prov['url']})"
    label = claim.get("label", "")
    return f"{value} [{label}]" if label else f"{value}"
