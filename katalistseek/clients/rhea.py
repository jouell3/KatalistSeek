"""Rhea client: molecule (SMILES) -> curated reactions that produce/consume it ->
EC + reviewed UniProt enzymes, each grounded."""
from __future__ import annotations
import re
import httpx
from rdkit import Chem
from ..http import get_json, get_text, post_json
from ..provenance import Provenance, Claim, now_iso

_UNICHEM_CONN_URL = "https://www.ebi.ac.uk/unichem/api/v1/connectivity"
_UNICHEM_TRIES = 3
_TIMEOUT = 45.0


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
_UNIPROT_ENTRY = "https://www.uniprot.org/uniprotkb/{acc}/entry"
_MATCH_CAP = 25
_UNIPROT_CAP = 25


def _reactions_for_chebi(chebi_id: str, client=None) -> list[dict]:
    data = get_json(_RHEA_SEARCH_URL, params={
        "query": chebi_id, "columns": "rhea-id,equation,htmlequation",
        "format": "json", "limit": _MATCH_CAP,
    }, client=client)
    return data.get("results", [])


def _side_chebis(html_side: str) -> set[str]:
    return {"CHEBI:" + m for m in re.findall(r'data-molid="chebi:(\d+)"', html_side or "")}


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
    }, client=client)
    out = []
    for e in data.get("results", []):
        acc = e.get("primaryAccession")
        if not acc:
            continue
        rn = (e.get("proteinDescription") or {}).get("recommendedName") or {}
        ecs = rn.get("ecNumbers") or []
        ec_val = ecs[0].get("value") if ecs else None
        prov = Provenance("UniProt", acc, _UNIPROT_ENTRY.format(acc=acc), now_iso())
        out.append({
            "accession": Claim(value=acc, label="grounded", provenance=prov),
            "protein_name": (rn.get("fullName") or {}).get("value"),
            "ec": Claim(value=ec_val, label="grounded", provenance=prov) if ec_val else None,
            "organism": (e.get("organism") or {}).get("scientificName"),
            "reviewed": str(e.get("entryType", "")).startswith("UniProtKB reviewed"),
        })
    return out


def reaction_ec(rhea_num, client=None):
    """The EC number the Rhea reaction is annotated with (reaction-level), grounded to Rhea.
    Uses TSV: the JSON columns endpoint silently omits the ec column. None if no EC / on failure."""
    num = str(rhea_num).split(":")[-1]
    try:
        text = get_text(_RHEA_SEARCH_URL, params={
            "query": f"RHEA:{num}", "columns": "rhea-id,ec", "format": "tsv"}, client=client)
    except Exception:
        return None
    for line in text.splitlines()[1:]:  # skip header row
        cols = line.split("\t")
        if len(cols) >= 2 and cols[1].strip():
            ec = cols[1].strip()
            ec = ec[3:] if ec.upper().startswith("EC:") else ec
            if ec:
                return Claim(ec, "grounded",
                             Provenance("Rhea", f"RHEA:{num}", _RHEA_URL.format(num=num), now_iso()))
    return None


def query_rhea(smiles: str, client: httpx.Client | None = None) -> dict:
    try:
        variants = chebi_variants(smiles, client=client)
    except Exception as e:
        return {"error": f"Rhea/UniChem resolution failed: {e}"}
    empty = {"query": smiles, "molecule_chebi": None, "n_matches": 0, "matches": []}
    if not variants:
        return empty
    target_set = set(variants)
    try:
        seen, matches = set(), []
        for chebi in variants:
            for rx in _reactions_for_chebi(chebi, client=client):
                num = rx.get("id")
                if not num or num in seen:
                    continue
                seen.add(num)
                rhea_id, rhea_url = f"RHEA:{num}", _RHEA_URL.format(num=num)
                direction = _direction(rx.get("htmlequation"), target_set)
                enzymes = _enzymes_for_rhea(num, client=client)
                ec_claim = reaction_ec(num, client=client)
                matches.append({
                    "rhea_id": rhea_id, "rhea_url": rhea_url,
                    "equation": rx.get("equation"), "direction": direction,
                    "ec": ec_claim, "enzymes": enzymes[:_UNIPROT_CAP],
                })
        matches.sort(key=lambda m: m["direction"] != "produces")  # produces first
        return {"query": smiles, "molecule_chebi": variants[0],
                "n_matches": len(matches), "matches": matches[:_MATCH_CAP]}
    except Exception as e:
        return {"error": f"Rhea query failed: {e}"}
