"""Rhea client: molecule (SMILES) -> curated reactions that produce/consume it ->
EC + reviewed UniProt enzymes, each grounded."""
from __future__ import annotations
import re
import httpx
from rdkit import Chem
from ..http import get_json, get_text, post_json
from ..provenance import Provenance, Claim, now_iso
from .uniprot import _parse_enzymes

_UNICHEM_CONN_URL = "https://www.ebi.ac.uk/unichem/api/v1/connectivity"
_UNICHEM_TRIES = 3
_TIMEOUT = 45.0
_RETRIES = 2   # extra attempts on a Rhea/UniProt read timeout (Rhea/ExPASy is slow + flaky)


def chebi_variants(smiles: str, client: httpx.Client | None = None) -> list[str]:
    """All ChEBI ids sharing this molecule's InChIKey connectivity (neutral + charged
    forms). Rhea writes reactions with charged forms, so keeping the whole set lets us
    recognise the molecule on either side. [] if unparseable or no ChEBI match."""
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return []
    inchikey = Chem.MolToInchiKey(mol)
    last_exc = None
    for _ in range(_UNICHEM_TRIES):  # UniChem is slow/flaky; retry a few times
        try:
            data = post_json(_UNICHEM_CONN_URL, {"type": "inchikey", "compound": inchikey},
                             timeout=_TIMEOUT, client=client)
            if not isinstance(data, dict):
                return []
            seen, variants = set(), []
            for src in data.get("sources", []):
                cid = src.get("compoundId")
                if str(src.get("shortName", "")).lower() == "chebi" and cid:
                    # Always canonicalize: strip any prefix, then rebuild as CHEBI:<digits>
                    num = str(cid).split(":")[-1]
                    norm = f"CHEBI:{num}"
                    if norm not in seen:
                        seen.add(norm)
                        variants.append(norm)
            return variants  # [] if no ChEBI form (unresolvable, not an error)
        except Exception as e:
            last_exc = e
    raise last_exc  # UniChem unreachable after retries -> let query_rhea surface it


_RHEA_SEARCH_URL = "https://www.rhea-db.org/rhea"
_RHEA_URL = "https://www.rhea-db.org/rhea/{num}"
_UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
_MATCH_CAP = 25
_UNIPROT_CAP = 25


def _reactions_for_chebi(chebi_id: str, client=None) -> list[dict]:
    data = get_json(_RHEA_SEARCH_URL, params={
        "query": chebi_id, "columns": "rhea-id,equation,htmlequation",
        "format": "json", "limit": _MATCH_CAP,
    }, client=client, timeout=_TIMEOUT, retries=_RETRIES)
    return data.get("results", [])


def _side_chebis(html_side: str) -> set[str]:
    return {"CHEBI:" + m for m in re.findall(r'data-molid="chebi:(\d+)"', html_side or "")}


def _sides_chebis(htmlequation: str):
    parts = (htmlequation or "").split(" = ")
    if len(parts) != 2:
        return set(), set()
    return _side_chebis(parts[0]), _side_chebis(parts[1])


def _direction(htmlequation: str, targets: set[str]) -> str:
    parts = (htmlequation or "").split(" = ")
    if len(parts) != 2:
        return "unknown"
    in_left = bool(targets & _side_chebis(parts[0]))
    in_right = bool(targets & _side_chebis(parts[1]))
    if in_left and not in_right:
        return "consumes"
    if in_right and not in_left:
        return "produces"
    if in_left and in_right:
        return "both"
    return "unknown"


def _enzymes_for_rhea(num: str, client=None) -> list[dict]:
    data = get_json(_UNIPROT_SEARCH, params={
        "query": f"(rhea:{num}) AND (reviewed:true)",
        "fields": "accession,protein_name,organism_name,ec",
        "format": "json", "size": _UNIPROT_CAP,
    }, client=client, timeout=_TIMEOUT, retries=_RETRIES)
    return _parse_enzymes(data.get("results", []))


def reactions_for_ec(ec: str, *, client: httpx.Client | None = None) -> list[str]:
    """Rhea reaction ids annotated with this EC number (Rhea search by `ec:`). Grounds a substrate
    for enzymes whose own UniProt comment carries no Rhea xref but whose EC maps to a concrete Rhea
    reaction (e.g. chalcone isomerase EC 5.5.1.6 -> RHEA:79891, naringenin chalcone). [] on blank/no match."""
    ec = (ec or "").strip()
    if not ec:
        return []
    data = get_json(_RHEA_SEARCH_URL, params={
        "query": f"ec:{ec}", "columns": "rhea-id", "format": "json", "limit": _MATCH_CAP,
    }, client=client, timeout=_TIMEOUT, retries=_RETRIES)
    return [f"RHEA:{r['id']}" for r in data.get("results", []) if r.get("id")]


def reaction_ec(rhea_num, client=None):
    """The EC number the Rhea reaction is annotated with (reaction-level), grounded to Rhea.
    Uses TSV: the JSON columns endpoint silently omits the ec column.
    Returns None if the reaction has no EC annotation; propagates transport/HTTP errors."""
    num = str(rhea_num).split(":")[-1]
    text = get_text(_RHEA_SEARCH_URL, params={
        "query": f"RHEA:{num}", "columns": "rhea-id,ec", "format": "tsv"},
        client=client, timeout=_TIMEOUT, retries=_RETRIES)
    for line in text.splitlines()[1:]:  # skip header row
        cols = line.split("\t")
        if len(cols) >= 2 and cols[1].strip():
            ec = cols[1].strip()
            ec = ec[3:] if ec.upper().startswith("EC:") else ec
            if ec:
                return Claim(ec, "grounded",
                             Provenance("Rhea", f"RHEA:{num}", _RHEA_URL.format(num=num), now_iso()))
    return None


def rhea_reactions_for_chebis(chebi_ids: list[str], client: httpx.Client | None = None) -> dict:
    """Given resolved ChEBI ids (a molecule's connectivity forms), return
    {molecule_chebi, matches} where matches are the curated Rhea reactions (each with
    direction, ec Claim, enzymes, left/right chebis), produces-first. Direction is judged
    against the set of chebi_ids. No UniChem — pure Rhea/UniProt. Raises on Rhea failure."""
    if not chebi_ids:
        return {"molecule_chebi": None, "matches": []}
    target_set = set(chebi_ids)
    seen, matches = set(), []
    for chebi in chebi_ids:
        for rx in _reactions_for_chebi(chebi, client=client):
            num = rx.get("id")
            if not num or num in seen:
                continue
            seen.add(num)
            rhea_id, rhea_url = f"RHEA:{num}", _RHEA_URL.format(num=num)
            direction = _direction(rx.get("htmlequation"), target_set)
            enzymes = _enzymes_for_rhea(num, client=client)
            ec_claim = reaction_ec(num, client=client)
            left_chebis, right_chebis = _sides_chebis(rx.get("htmlequation"))
            matches.append({
                "rhea_id": rhea_id, "rhea_url": rhea_url,
                "equation": rx.get("equation"), "direction": direction,
                "ec": ec_claim, "enzymes": enzymes,
                "left_chebis": left_chebis, "right_chebis": right_chebis,
            })
    matches.sort(key=lambda m: m["direction"] != "produces")  # produces first
    return {"molecule_chebi": chebi_ids[0], "matches": matches}


def reaction_chebis(rhea_id: str, *, client: httpx.Client | None = None) -> tuple[list[str], list[str]]:
    """(substrate-side, product-side) ChEBI ids — (left, right) as written in Rhea — via the search
    endpoint's htmlequation + the existing _sides_chebis. ([], []) on blank id or no match."""
    rid = (rhea_id or "").strip()
    if not rid:
        return [], []
    data = get_json(_RHEA_SEARCH_URL, params={
        "query": rid, "columns": "rhea-id,htmlequation", "format": "json", "limit": 1,
    }, client=client, timeout=_TIMEOUT, retries=_RETRIES)
    results = data.get("results") or []
    if not results:
        return [], []
    left, right = _sides_chebis(results[0].get("htmlequation", ""))
    return sorted(left), sorted(right)


def substrate_side_chebis(rhea_id: str, *, client: httpx.Client | None = None) -> list[str]:
    """The substrate-side (left) ChEBI ids of a reaction. Thin wrapper over reaction_chebis."""
    return reaction_chebis(rhea_id, client=client)[0]


def query_rhea(smiles: str, client: httpx.Client | None = None) -> dict:
    try:
        variants = chebi_variants(smiles, client=client)
    except Exception as e:
        return {"error": f"Rhea/UniChem resolution failed: {e}"}
    if not variants:
        return {"query": smiles, "molecule_chebi": None, "n_matches": 0, "matches": []}
    try:
        res = rhea_reactions_for_chebis(variants, client=client)
    except Exception as e:
        return {"error": f"Rhea query failed: {e}"}
    matches = res["matches"]
    return {"query": smiles, "molecule_chebi": res["molecule_chebi"],
            "n_matches": len(matches), "matches": matches[:_MATCH_CAP]}
