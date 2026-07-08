"""Reaction depiction: turn a Rhea reaction into drawable participant SMILES + text
fallbacks. Structures come from ChEBI (grounded); non-drawable participants (cofactors,
macromolecules, generic R-groups) are returned as text names, never silently dropped."""
from __future__ import annotations
import re
import httpx
from rdkit import Chem
from .http import get_json
from .clients.chebi import chebi_smiles

_RHEA_URL = "https://www.rhea-db.org/rhea"
_ANCHOR = re.compile(r'<a[^>]*data-molid="chebi:(\d+)"[^>]*>(.*?)</a>', re.I | re.S)
_TAGS = re.compile(r"<[^>]+>")


def _clean(name: str) -> str:
    return _TAGS.sub("", name or "").strip()


def _side(html_side: str) -> list[dict]:
    return [{"chebi": f"CHEBI:{cid}", "name": _clean(nm)} for cid, nm in _ANCHOR.findall(html_side or "")]


def parse_participants(htmlequation: str) -> tuple[list[dict], list[dict]]:
    parts = (htmlequation or "").split(" = ")
    if len(parts) != 2:
        return [], []
    return _side(parts[0]), _side(parts[1])


def _htmlequation(rhea_num: str, client=None) -> str | None:
    num = str(rhea_num).split(":")[-1]
    try:
        data = get_json(_RHEA_URL, params={"query": f"RHEA:{num}",
                        "columns": "rhea-id,equation,htmlequation", "format": "json"}, client=client)
        results = data.get("results") or []
        return results[0].get("htmlequation") if results else None
    except Exception:
        return None


def _resolve(participants: list[dict], client) -> tuple[list[str], list[str]]:
    """(drawable_smiles, undrawable_names) for one side."""
    smiles, undrawable = [], []
    for p in participants:
        smi = chebi_smiles(p["chebi"], client=client)
        if smi and Chem.MolFromSmiles(smi) is not None:
            smiles.append(smi)
        else:
            undrawable.append(p["name"])
    return smiles, undrawable


def reaction_depiction(rhea_num: str, client: httpx.Client | None = None) -> dict:
    empty = {"reactant_smiles": [], "product_smiles": [], "undrawable": [], "drawable": False}
    html = _htmlequation(rhea_num, client=client)
    if not html:
        return empty
    reactants, products = parse_participants(html)
    r_smi, r_un = _resolve(reactants, client)
    p_smi, p_un = _resolve(products, client)
    return {
        "reactant_smiles": r_smi,
        "product_smiles": p_smi,
        "undrawable": r_un + p_un,
        "drawable": bool(r_smi and p_smi),
    }
