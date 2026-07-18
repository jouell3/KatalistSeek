"""UniProt client: enzyme records as grounded Claims."""
from __future__ import annotations
import httpx
import re
from ..http import get_json
from ..provenance import Provenance, Claim, now_iso

_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
_ENTRY = "https://www.uniprot.org/uniprotkb/{acc}/entry"
_ENTRY_JSON = "https://rest.uniprot.org/uniprotkb/{acc}"
_FEATURE_ROLE = {"Binding site": "binding", "Active site": "catalytic", "Site": "site"}


def _parse_enzymes(results: list) -> list[dict]:
    out = []
    for e in results or []:
        acc = e.get("primaryAccession")
        if not acc:
            continue
        rn = (e.get("proteinDescription") or {}).get("recommendedName") or {}
        ecs = rn.get("ecNumbers") or []
        ec_val = ecs[0].get("value") if ecs else None
        prov = Provenance("UniProt", acc, _ENTRY.format(acc=acc), now_iso())
        out.append({
            "accession": Claim(acc, "grounded", prov),
            "protein_name": (rn.get("fullName") or {}).get("value"),
            "ec": Claim(ec_val, "grounded", prov) if ec_val else None,
            "organism": (e.get("organism") or {}).get("scientificName"),
            "reviewed": str(e.get("entryType", "")).startswith("UniProtKB reviewed"),
        })
    return out


def enzymes_by_ec(ec: str, client: httpx.Client | None = None, size: int = 10) -> list[dict]:
    """Reviewed UniProt enzymes annotated with this EC number.
    Returns [] on empty EC or a genuine empty result; propagates transport/HTTP errors."""
    ec = (ec or "").strip()
    if not ec:
        return []
    data = get_json(_SEARCH, params={
        "query": f"(ec:{ec}) AND (reviewed:true)",
        "fields": "accession,protein_name,organism_name,ec",
        "format": "json", "size": size}, client=client)
    return _parse_enzymes(data.get("results", []))


def binding_residues(accession: str, client: httpx.Client | None = None) -> list[dict]:
    """Annotated binding/active-site residues for one accession, as grounded Claims.

    Tier-1 source for pocket resolution. Each feature location is expanded to
    individual residue positions. Returns [] when the entry carries no such
    features (a genuine empty result, not an error)."""
    accession = (accession or "").strip()
    if not accession:
        return []
    data = get_json(_ENTRY_JSON.format(acc=accession), params={
        "fields": "ft_binding,ft_act_site,ft_site", "format": "json"}, client=client)
    prov = Provenance("UniProt", accession, _ENTRY.format(acc=accession), now_iso())
    out: list[dict] = []
    for ft in data.get("features", []):
        role = _FEATURE_ROLE.get(ft.get("type"))
        if not role:
            continue
        loc = ft.get("location") or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        if start is None or end is None:
            continue
        ligand = (ft.get("ligand") or {}).get("name")
        for pos in range(int(start), int(end) + 1):
            out.append({"position": pos, "role": role, "ligand": ligand,
                        "residue": Claim(pos, "grounded", prov)})
    return out


# UniProt accession pattern (official): fast-path a typed accession to a direct entry fetch.
_ACCESSION_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")


def search_enzymes(query: str, *, size: int = 10, client: httpx.Client | None = None) -> list[dict]:
    """Free-text / accession search -> reviewed-first grounded candidates (the _parse_enzymes shape).
    Empty query -> []. Transport/HTTP errors propagate (fail loud)."""
    query = (query or "").strip()
    if not query:
        return []
    data = get_json(_SEARCH, params={
        "query": f"({query}) AND (reviewed:true)",
        "fields": "accession,protein_name,organism_name,ec",
        "format": "json", "size": size}, client=client)
    return _parse_enzymes(data.get("results", []))


def resolve_accession(text: str) -> str | None:
    """Return the accession (trimmed, upper-cased) if `text` is a UniProt accession, else None."""
    t = (text or "").strip().upper()
    return t if _ACCESSION_RE.match(t) else None


def catalytic_reactions(accession: str, *, client: httpx.Client | None = None) -> list[dict]:
    """The enzyme's OWN annotated reactions: entry catalytic-activity comments ->
    [{rhea_id, equation, ec}] (grounded). [] when the entry has no catalytic-activity comment.

    NOTE: the live UniProt REST API returns the comment type as "CATALYTIC ACTIVITY" (a space),
    NOT "CATALYTIC_ACTIVITY". We normalise underscores to spaces so both forms match."""
    accession = (accession or "").strip()
    if not accession:
        return []
    data = get_json(_ENTRY_JSON.format(acc=accession),
                    params={"fields": "cc_catalytic_activity", "format": "json"}, client=client)
    out: list[dict] = []
    for c in data.get("comments", []):
        if (c.get("commentType") or "").replace("_", " ") != "CATALYTIC ACTIVITY":
            continue
        rxn = c.get("reaction") or {}
        rhea = next((x.get("id") for x in (rxn.get("reactionCrossReferences") or [])
                     if x.get("database") == "Rhea"), None)
        out.append({"rhea_id": rhea, "equation": rxn.get("name"), "ec": rxn.get("ecNumber")})
    return out


_STEP_SUFFIX_RE = re.compile(r":\s*step\s+\d+\s*/\s*\d+\.?\s*$", re.IGNORECASE)


def _pathway_leaf(text: str) -> str:
    """The pathway-grouping name from one UniProt PATHWAY comment's ';'-separated hierarchy
    string. UniProt convention: "Category; Pathway; step-description: step N/M." — when the
    LAST segment carries a UniPathway step qualifier (": step N/M"), that segment names ONE
    enzyme's own specific reaction within the pathway (e.g. "pyruvate from D-glyceraldehyde
    3-phosphate: step 1/5" for GAPDH), not the shared pathway every family member is annotated
    to — so the grouping term is the segment BEFORE it (e.g. "glycolysis"). A comment with no
    step qualifier (e.g. "Secondary metabolite biosynthesis; flavonoid biosynthesis", which has
    no UniPathway step-ontology entry) keeps the prior behaviour: the last segment is the name."""
    segments = [s.strip() for s in text.split(";")]
    if len(segments) >= 2 and _STEP_SUFFIX_RE.search(segments[-1]):
        return segments[-2]
    return segments[-1]


def pathway_annotation(accession: str, *, client: httpx.Client | None = None) -> dict:
    """Grounded PATHWAY comment leaf term(s) + organism for an accession.

    {"pathways": list[str], "taxon_id": str|None, "organism": str|None}. Each pathway name is
    parsed from its comment's text by ``_pathway_leaf`` (see there for the UniPathway
    step-qualifier caveat). An entry with no PATHWAY comment yields pathways: []; that is a
    genuine empty result, not an error."""
    accession = (accession or "").strip()
    if not accession:
        return {"pathways": [], "taxon_id": None, "organism": None}
    data = get_json(_ENTRY_JSON.format(acc=accession),
                    params={"fields": "cc_pathway,organism_name", "format": "json"}, client=client)
    pathways = []
    for c in data.get("comments", []):
        if (c.get("commentType") or "") != "PATHWAY":
            continue
        for t in c.get("texts", []):
            value = t.get("value")
            if value:
                pathways.append(_pathway_leaf(value))
    organism = data.get("organism") or {}
    taxon_id = organism.get("taxonId")
    return {"pathways": pathways,
            "taxon_id": str(taxon_id) if taxon_id is not None else None,
            "organism": organism.get("scientificName")}


def enzymes_in_pathway(pathway: str, taxon_id: str, *, reviewed: bool = True,
                       size: int = 25, client: httpx.Client | None = None) -> list[dict]:
    """Enzymes co-annotated to `pathway` in organism `taxon_id` (grounded UniProt search).
    Returns [] on a missing pathway/taxon_id or a genuine empty result; propagates transport/HTTP errors."""
    pathway = (pathway or "").strip()
    taxon_id = str(taxon_id or "").strip()
    if not pathway or not taxon_id:
        return []
    query = (f'(cc_pathway:"{pathway}") AND (organism_id:{taxon_id}) '
             f'AND (reviewed:{"true" if reviewed else "false"})')
    data = get_json(_SEARCH, params={
        "query": query,
        "fields": "accession,protein_name,ec,gene_names,organism_name",
        "format": "json", "size": size}, client=client)
    out = []
    for e in data.get("results", []):
        acc = e.get("primaryAccession")
        if not acc:
            continue
        rn = (e.get("proteinDescription") or {}).get("recommendedName") or {}
        ecs = rn.get("ecNumbers") or []
        genes = e.get("genes") or []
        gene = (genes[0].get("geneName") or {}).get("value") if genes else None
        out.append({"accession": acc,
                    "protein_name": (rn.get("fullName") or {}).get("value"),
                    "ec": ecs[0].get("value") if ecs else None,
                    "gene": gene})
    return out


def entry_summary(accession: str, *, client: httpx.Client | None = None) -> dict | None:
    """One grounded dossier record for an accession, or None when it does not resolve."""
    accession = (accession or "").strip()
    if not accession:
        return None
    try:
        data = get_json(_ENTRY_JSON.format(acc=accession),
                        params={"fields": "accession,protein_name,organism_name,ec,sequence",
                                "format": "json"}, client=client)
    except httpx.HTTPStatusError:
        return None
    if not data or not data.get("primaryAccession"):
        return None
    rn = (data.get("proteinDescription") or {}).get("recommendedName") or {}
    ecs = rn.get("ecNumbers") or []
    return {"accession": data["primaryAccession"],
            "protein_name": (rn.get("fullName") or {}).get("value"),
            "ec": ecs[0].get("value") if ecs else None,
            "organism": (data.get("organism") or {}).get("scientificName"),
            "reviewed": str(data.get("entryType", "")).startswith("UniProtKB reviewed"),
            "sequence_length": (data.get("sequence") or {}).get("length")}
