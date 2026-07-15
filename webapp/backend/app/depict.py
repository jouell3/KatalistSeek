"""SVG depiction for molecules and reactions — RDKit, rendered server-side, served as crisp,
themeable SVG the HTML embeds via <img>. Drawing a structure that was already grounded (a resolved
SMILES, or a Rhea reaction's ChEBI participants) invents no identifier — THE ONE RULE is untouched.
Reaction participant SMILES come from the core's grounded `depict.reaction_depiction`."""
from __future__ import annotations
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D


def molecule_svg(smiles: str, w: int = 320, h: int = 240, highlight_atoms=None) -> str | None:
    """2D structure as SVG. `highlight_atoms` (heavy-atom indices, e.g. the structural delta vs a
    target) are tinted light-red so a non-chemist can spot what changed — mirrors the Streamlit
    `draw_molecule_highlighted`. Highlighting a grounded structure invents no identifier."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    d.drawOptions().padding = 0.06
    hl = list(highlight_atoms or [])
    if hl:
        colors = {i: (1.0, 0.6, 0.6) for i in hl}   # light red, matching RDKit's default highlight tint
        rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=hl, highlightAtomColors=colors)
    else:
        rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    return d.GetDrawingText()


def reaction_svg(reactant_smiles: list[str], product_smiles: list[str],
                 w: int = 560, h: int = 220) -> str | None:
    rxn = AllChem.ChemicalReaction()
    added = False
    for s in reactant_smiles or []:
        m = Chem.MolFromSmiles((s or "").strip())
        if m is not None:
            rxn.AddReactantTemplate(m); added = True
    for s in product_smiles or []:
        m = Chem.MolFromSmiles((s or "").strip())
        if m is not None:
            rxn.AddProductTemplate(m)
    if not added:
        return None
    d = rdMolDraw2D.MolDraw2DSVG(w, h)
    d.DrawReaction(rxn)
    d.FinishDrawing()
    return d.GetDrawingText()
