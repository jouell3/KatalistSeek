"""Mode 1: 'How do I make [target]?' -> grounded candidate enzymes that produce it.
Tier A only (Rhea-first). Refuses to invent when nothing grounds -- the honesty control."""
from __future__ import annotations
import httpx
from rdkit import Chem
from ..clients.pubchem import name_to_smiles
from ..clients.coconut import is_natural_product
from ..clients.rhea import query_rhea
from ..clients.uniprot import enzymes_by_ec
from ..provenance import Claim, Provenance, now_iso
from .pocket import resolve_pocket


def build_candidates(producing, *, client=None):
    """Build Mode-1 candidates from producing-direction Rhea matches: direct
    rhea-reaction enzymes + EC-bridge enzymes, deduped by accession. Returns
    (candidates, retrieval_errors). Shared by run_mode1 and the discovery bridge."""
    seen: set[str] = set()
    candidates: list[dict] = []
    retrieval_errors: list[str] = []
    for m in producing:
        for e in m["enzymes"]:
            acc = e["accession"].value
            if acc in seen:
                continue
            seen.add(acc)
            candidates.append({
                "accession": e["accession"], "protein_name": e.get("protein_name"),
                "ec": e.get("ec"), "organism": e.get("organism"), "reviewed": e.get("reviewed"),
                "rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "reaction_ec": m.get("ec"),
                "reaction_equation": m["equation"], "grounding": "rhea-reaction",
            })
        ec_claim = m.get("ec")
        if ec_claim:
            try:
                bridge_enzymes = enzymes_by_ec(ec_claim.value, client=client)
            except Exception as exc:
                retrieval_errors.append(
                    f"EC-bridge lookup for {ec_claim.value} (reaction {m['rhea_id']}) failed: {exc}")
                continue
            for e in bridge_enzymes:
                acc = e["accession"].value
                if acc in seen:
                    continue
                seen.add(acc)
                candidates.append({
                    "accession": e["accession"], "protein_name": e.get("protein_name"),
                    "ec": e.get("ec"), "organism": e.get("organism"), "reviewed": e.get("reviewed"),
                    "rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "reaction_ec": ec_claim,
                    "reaction_equation": m["equation"], "grounding": "ec",
                })
    return candidates, retrieval_errors


def run_mode1(name: str, client: httpx.Client | None = None,
              gate_on_natural: bool = False, with_pockets: bool = False,
              smiles: str | None = None, label: str | None = None) -> dict:
    display = label or name
    out = {"target": display, "smiles": None, "natural_signal": None,
           "candidates": [], "grounded": False, "message": ""}

    if smiles:
        # SMILES-input path: the user picked a grounded analogue's structure — reuse it directly
        # (THE ONE RULE: a live-retrieved structure, not recall). Skip name->SMILES resolution.
        mol = Chem.MolFromSmiles(smiles.strip())
        if mol is None:
            out["message"] = (f"Could not use the provided structure for '{display}': "
                              f"'{smiles}' is not a valid SMILES.")
            return out
        canonical = Chem.MolToSmiles(mol)
        prov = Provenance("provided structure", display, None, now_iso())
        out["smiles"] = Claim(value=canonical, label="grounded", provenance=prov)
        smiles = canonical
    else:
        resolved = name_to_smiles(name, client=client)
        if "error" in resolved:
            out["message"] = f"Could not resolve '{name}' to a structure: {resolved['error']}"
            return out
        out["smiles"] = resolved["smiles"]
        smiles = resolved["smiles"].value

    signal = is_natural_product(smiles, client=client)
    out["natural_signal"] = signal
    if "error" in signal:
        if gate_on_natural:
            out["message"] = (
                f"Natural-product gate cannot be evaluated: COCONUT signal unavailable "
                f"({signal['error']}). Refusing to proceed on an unverified target."
            )
            return out
        # Gate off: record the unavailability and continue to Rhea.
        out["np_note"] = f"natural-product signal unavailable: {signal['error']}"
    elif gate_on_natural and signal.get("label") == "not-natural":
        out["message"] = (f"'{name}' is not in COCONUT (natural-product gate is ON): "
                          "stopping. Turn the gate off to proceed on non-natural targets.")
        return out

    rhea = query_rhea(smiles, client=client)
    if "error" in rhea:
        out["message"] = f"Rhea retrieval failed: {rhea['error']}"
        return out
    out["rhea_matches"] = rhea.get("matches", [])   # reused by the analogue tab for grounding
    producing = [m for m in rhea.get("matches", []) if m["direction"] == "produces"]
    if not producing:
        out["message"] = (f"Could not ground a curated reaction that PRODUCES '{name}' in Rhea. "
                          "Refusing to invent a precursor or enzyme.")
        return out

    candidates, retrieval_errors = build_candidates(producing, client=client)
    out["candidates"] = candidates
    # Curated producing reactions that yielded NO grounded enzyme (no UniProt sequence carries
    # the EC or cross-refs the reaction). The reaction is real; the enzyme is unknown, never
    # invented — surface it (orange), don't silently drop it.
    cand_rhea_ids = {c["rhea_id"] for c in candidates}
    out["enzymeless_reactions"] = [
        {"rhea_id": m["rhea_id"], "rhea_url": m["rhea_url"], "equation": m["equation"],
         "direction": m["direction"], "ec": m.get("ec")}
        for m in producing if m["rhea_id"] not in cand_rhea_ids]

    if out["candidates"]:
        out["grounded"] = True
        base = (f"Grounded {len(out['candidates'])} candidate enzyme(s) that produce '{name}' "
                f"across {len(producing)} curated Rhea reaction(s).")
        if retrieval_errors:
            errors_summary = "; ".join(retrieval_errors)
            out["message"] = (f"{base} NOTE: some EC-bridge lookups failed (partial result): "
                              f"{errors_summary}")
        else:
            out["message"] = base
    elif retrieval_errors:
        # Producing reactions exist but ALL enzyme lookups failed — fail loud.
        errors_summary = "; ".join(retrieval_errors)
        out["grounded"] = False
        out["message"] = (
            f"Enzyme retrieval failed for '{name}': producing reaction(s) were found in Rhea "
            f"but the EC-bridge lookup(s) errored — candidates cannot be confirmed. "
            f"Details: {errors_summary}"
        )
    else:
        # Producing reactions exist, lookups succeeded, but no annotated enzymes were found.
        out["grounded"] = False
        out["message"] = (
            f"Producing reaction(s) for '{name}' were found in Rhea, but no annotated or "
            "EC-linked enzymes were returned (retrieval succeeded; genuinely empty result)."
        )

    # Attach a pocket to every surfaced candidate; candidates only exist on a
    # grounded result, so no separate grounded-check is needed.
    if with_pockets and out["candidates"]:
        for cand in out["candidates"]:
            try:
                cand["pocket"] = resolve_pocket(
                    cand["accession"].value, candidates=out["candidates"], client=client)
            except Exception as exc:                 # never let a pocket abort the run
                cand["pocket"] = None
                cand["pocket_note"] = f"pocket resolution failed: {exc}"
    return out


def _acc_value(cand: dict):
    acc = cand.get("accession")
    return getattr(acc, "value", acc)


def seed_from_mode1(result: dict) -> str | None:
    """Pick the accession to BLAST from a Mode-1 result: a reviewed candidate
    bearing an EC first, then any reviewed, then any candidate. Never invents one."""
    cands = result.get("candidates") or []
    for c in cands:
        if c.get("reviewed") and c.get("ec") is not None:
            return _acc_value(c)
    for c in cands:
        if c.get("reviewed"):
            return _acc_value(c)
    return _acc_value(cands[0]) if cands else None
