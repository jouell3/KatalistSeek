"""Reactome client: a pathway's ORDERED biochemical reactions with their molecules and
catalysing enzymes, in the same ``Reaction`` shape core/pathway_engine.py's Rhea-fallback bag
uses (``{"rhea_id", "enzymes", "substrates", "products"}``) -- so either source can feed the
same downstream ordering/UI. Reactome ContentService (open, CC-BY) is Plan A: cleaner curated
ordering than walking Rhea reactions by hand.

SPIKE FINDINGS (2026-07-19, live calls against reactome.org/ContentService, see
docs/superpowers/sdd/task-7-report.md for the full trace):

- ``GET /data/pathway/{stId}/containedEvents`` is a genuinely MIXED, flat list: fully-hydrated
  event dicts AND bare-int dbId references to events ALREADY described elsewhere in Reactome's
  object graph. This is Jackson's circular-reference dedup, not a "first occurrence wins"
  rule -- a dbId can appear as a bare int *before* its full dict shows up later in the same
  array. The endpoint already recursively flattens every descendant event across nested
  sub-Pathways into this one array (verified: R-HSA-70171 Glycolysis contained a nested
  "Regulation of glycolysis..." Pathway node *and* that sub-pathway's own Reaction children as
  flat siblings in the same list) -- so no recursion into ``Pathway``-schema children is
  needed; a ``schemaClass == "Pathway"`` item is just dropped.
- ``GET /data/query/{id}`` accepts EITHER a bare dbId (int) or an stId -- this is how bare-int
  refs get resolved to full records.
- A Reaction's ``input``/``output`` entries are TRIMMED SimpleEntity/EWAS shells (dbId,
  displayName, stId only) -- no crossReference/referenceEntity inline. Each participant needs
  its own ``/data/query/{dbId}`` fetch; THEN ``referenceEntity`` appears, with
  ``databaseName == "ChEBI"`` and ``identifier`` the bare ChEBI number (e.g. "4167" for
  D-glucopyranose) and ``name`` a list (first entry is the preferred label).
- A Reaction's ``catalystActivity[]`` entries are ALSO trimmed (dbId/displayName/
  catalyzedEvent only, no ``activity`` or ``physicalEntity``). A follow-up
  ``/data/query/{catalystActivity dbId}`` gives ``activity.ecNumber`` (a real EC, e.g.
  "2.7.1.2" for glucokinase) and ``physicalEntity`` (a dbId, sometimes bare int, sometimes an
  equally-trimmed inline dict -- both need their own fetch regardless).
- The catalysing ``physicalEntity`` is not always a single protein: it can be a
  ``Complex`` (``hasComponent``, e.g. a homodimer or a protein:Mg2+ complex) or a
  ``Set``/``CandidateSet``/``DefinedSet`` (``hasMember`` + ``hasCandidate``, e.g. glucokinase
  vs. the 3 isozyme hexokinases). Both need recursive resolution down to leaf
  ``EntityWithAccessionedSequence`` nodes whose OWN ``referenceEntity.databaseName == "UniProt"``
  gives the accession. Non-protein members (e.g. a Mg2+ ion) simply yield no accession --
  never an error. Verified: R-HSA-70420 (HK1,2,3,GCK,HKDC1 phosphorylate Glc) resolves through
  a CandidateSet to GCK=P35557 + 3 hexokinase isozymes; R-HSA-70454 (TPI1 dimer) resolves
  through a homodimer Complex (same dbId listed twice -- deduped here) to TPI1=P60174-shaped
  single accession.
- ``crossReference`` on the Reaction itself carries a Rhea id when Reactome has cross-mapped
  it (``{"databaseName": "RHEA", "identifier": "17826"}`` -- verified on R-HSA-70420, mapped to
  RHEA:17826); absent on some reactions (e.g. purely regulatory ones), in which case
  ``rhea_id`` stays None, never guessed.
- ``precedingEvent`` gives real sequence order, but can point OUTSIDE the pathway's own event
  set (verified: R-HSA-70420's precedingEvent is a gene-expression regulatory BlackBoxEvent not
  present in Glycolysis's own containedEvents at all). Edges are therefore filtered to targets
  within the pathway's own resolved event set before topological ordering; out-of-set
  precedents are silently not edges (that reaction becomes a root/branch start), never dropped
  or errored.
- Filtering "regulatory vs. metabolic backbone" is explicitly NOT this client's job (see the
  Mode-3 design doc's separate backbone/cofactor-filtering layer) -- ``ordered_reactions``
  returns every ``Reaction``/``BlackBoxEvent`` step Reactome's containedEvents exposes for
  the pathway (including side-loop regulatory reactions, e.g. PFKFB1 phosphorylation cycles),
  ordered as well as precedingEvent allows. Picking the metabolic backbone out of this bag is
  the same downstream job core/pathway.order_pathway already does for the Rhea-fallback bag.

THE ONE RULE: every ChEBI id, UniProt accession, EC number, and Rhea id below is read verbatim
from a live Reactome (or, for SMILES, ChEBI/Rhea-index) response held in this call's context.
A field Reactome doesn't expose stays None -- never backfilled from memory."""
from __future__ import annotations

import time
from collections import deque

import httpx

from . import chebi, rhea_index
from ..http import get_json

_MAPPING = "https://reactome.org/ContentService/data/mapping/UniProt/{acc}/pathways"
_CONTAINED = "https://reactome.org/ContentService/data/pathway/{stid}/containedEvents"
_QUERY = "https://reactome.org/ContentService/data/query/{id}"

_EVENT_SCHEMAS = {"Reaction", "BlackBoxEvent", "Polymerisation", "Depolymerisation"}
# FailedReaction is deliberately excluded: it's Reactome's curated annotation that a reaction
# does NOT occur, not a genuine step -- including it would fabricate a pathway step.
_RETRY_SLEEP = 1.0    # backoff base between 429 retries -- ordered_reactions makes dozens of
                       # /data/query/{id} calls per pathway (one per participant/catalyst/member),
                       # and Reactome throttles bursts; a single 429 must not fail the whole fetch.


def _ref_id(ref):
    """A bare dbId, or the dbId of a (possibly trimmed) inline entity dict."""
    return ref.get("dbId") if isinstance(ref, dict) else ref


def _fetch(id_, client, cache, attempts: int = 4):
    """GET /data/query/{id} -- accepts a bare dbId or an stId. Cached per top-level
    ordered_reactions call: the same cofactor/complex entity is re-referenced across many
    reactions in a pathway (ATP, ADP, Mg2+ complexes, ...). Retries a 429 (rate limit) with
    backoff -- a real pathway's worth of per-entity fetches routinely trips Reactome's burst
    throttle; any other HTTP status or transport error propagates immediately (not transient)."""
    key = str(id_)
    if key in cache:
        return cache[key]
    for attempt in range(attempts):
        try:
            data = get_json(_QUERY.format(id=id_), client=client)
            cache[key] = data
            return data
        except httpx.HTTPStatusError as e:
            if e.response.status_code == 429 and attempt + 1 < attempts:
                time.sleep(_RETRY_SLEEP * (attempt + 1))
                continue
            raise


def _rhea_id(data: dict) -> str | None:
    for xr in data.get("crossReference") or []:
        if xr.get("databaseName") == "RHEA":
            ident = xr.get("identifier")
            return f"RHEA:{ident}" if ident else xr.get("displayName")
    return None


def _resolve_accessions(ref, client, cache, seen: set) -> list[dict]:
    """Recurse a catalysing physicalEntity down to its leaf protein(s). A leaf is any node
    whose OWN referenceEntity is a UniProt record; a Complex (hasComponent) or
    Set/CandidateSet/DefinedSet (hasMember + hasCandidate) recurses into its members. A
    non-protein member (e.g. a Mg2+ ion, ChEBI-typed) yields no accession, not an error.
    `seen` dedupes homodimers / repeated members within one catalyst resolution."""
    eid = _ref_id(ref)
    if eid is None or eid in seen:
        return []
    seen.add(eid)
    data = _fetch(eid, client, cache)
    entity_ref = data.get("referenceEntity")
    if isinstance(entity_ref, dict) and entity_ref.get("databaseName") == "UniProt":
        names = entity_ref.get("name") or []
        name = names[0] if names else data.get("displayName")
        return [{"accession": entity_ref.get("identifier"), "name": name}]
    out: list[dict] = []
    for key in ("hasComponent", "hasMember", "hasCandidate"):
        for member in data.get(key) or []:
            out.extend(_resolve_accessions(member, client, cache, seen))
    return out


def _catalyst_enzymes(ca_ref, client, cache) -> list[dict]:
    """One catalystActivity ref -> its {accession, name, ec} enzyme list (0, 1, or several
    for a candidate-isozyme set). EC comes from the activity's own GO molecular-function
    annotation (``activity.ecNumber``) -- a live Reactome value, applied to every accession
    resolved under this activity."""
    ca = _fetch(_ref_id(ca_ref), client, cache)
    ec = (ca.get("activity") or {}).get("ecNumber")
    pe = ca.get("physicalEntity")
    if pe is None:
        return []
    accessions = _resolve_accessions(pe, client, cache, seen=set())
    return [{"accession": a["accession"], "name": a["name"], "ec": ec} for a in accessions]


def _smiles_for(chebi_id: str | None, client, index, smiles_cache: dict) -> str | None:
    if not chebi_id:
        return None
    if chebi_id not in smiles_cache:
        smi = rhea_index.smiles_for_chebi(chebi_id, index) if index else None
        if not smi:
            try:
                smi = chebi.chebi_smiles(chebi_id, client=client)
            except Exception:
                smi = None
        smiles_cache[chebi_id] = smi
    return smiles_cache[chebi_id]


def _participant(ref, client, cache, index, smiles_cache) -> dict:
    """One input/output ref -> {"chebi", "name", "smiles"}. ChEBI id + name come straight
    from Reactome's own referenceEntity (avoids an extra chebi.chebi_name round-trip);
    SMILES resolves via the local Rhea/ChEBI index first, live ChEBI OLS4 as fallback (reusing
    the same caller-provided client) -- same convention as core/pathway_engine._participant. A
    non-ChEBI participant (e.g. a protein complex in a regulatory binding "reaction") yields
    chebi=None, never a guess."""
    data = _fetch(_ref_id(ref), client, cache)
    entity_ref = data.get("referenceEntity") or {}
    chebi_id = None
    if entity_ref.get("databaseName") == "ChEBI" and entity_ref.get("identifier"):
        chebi_id = f"CHEBI:{entity_ref['identifier']}"
    names = entity_ref.get("name") or []
    name = names[0] if names else data.get("displayName")
    return {"chebi": chebi_id, "name": name,
            "smiles": _smiles_for(chebi_id, client, index, smiles_cache)}


def _collect_event_ids(events: list) -> list:
    """containedEvents is a flat MIXED list (dicts + bare-int dbId refs, see module docstring)
    that already includes every descendant event of nested sub-Pathways. Returns the ordered,
    de-duplicated list of raw refs (dbId or dict) to resolve -- Pathway-schema dicts are
    dropped here (their own children are already flattened as siblings); everything else is
    resolved and re-filtered to Reaction/BlackBoxEvent after fetching (a bare int's schema
    isn't known until fetched)."""
    seen = set()
    out = []
    for item in events or []:
        if isinstance(item, dict) and item.get("schemaClass") == "Pathway":
            continue
        eid = _ref_id(item)
        if eid is None or eid in seen:
            continue
        seen.add(eid)
        out.append(eid)
    return out


def _topo_order(ids: list, preceding: dict) -> list:
    """Kahn's algorithm ordering `ids` by precedingEvent edges (preceding[i] = [j, ...] means
    j must come before i). Edges to ids outside this pathway's own event set are already
    filtered out by the caller. Ties (independent branch starts, or a cycle Reactome's data
    doesn't actually have) break by original encounter order -- deterministic, never invented
    sequence."""
    position = {i: n for n, i in enumerate(ids)}
    indeg = {i: 0 for i in ids}
    adj: dict = {i: [] for i in ids}
    for i in ids:
        for p in preceding.get(i, []):
            if p in indeg and p != i:
                adj[p].append(i)
                indeg[i] += 1
    ready = deque(sorted((i for i in ids if indeg[i] == 0), key=position.get))
    order = []
    while ready:
        i = ready.popleft()
        order.append(i)
        newly_ready = []
        for j in adj[i]:
            indeg[j] -= 1
            if indeg[j] == 0:
                newly_ready.append(j)
        if newly_ready:
            ready = deque(sorted(list(ready) + newly_ready, key=position.get))
    for i in ids:                      # leftover -> a real cycle; append, don't drop
        if i not in order:
            order.append(i)
    return order


def pathways_for_uniprot(accession: str, *, species: str | None = None,
                         client: httpx.Client | None = None) -> list[dict]:
    """UniProt accession -> the Reactome pathways it maps to: [{"stId", "name"}, ...].
    Empty (grounded) when Reactome has no pathway mapping for the accession -- Reactome
    signals that with a 404, not an empty 200 list. Any other transport/HTTP failure
    propagates (THE ONE RULE: never silently substitute an empty result for a real failure)."""
    acc = (accession or "").strip()
    if not acc:
        return []
    params = {"species": species} if species else None
    try:
        data = get_json(_MAPPING.format(acc=acc), params=params, client=client)
    except httpx.HTTPStatusError as e:
        if e.response.status_code == 404:
            return []
        raise
    return [{"stId": p.get("stId"), "name": p.get("displayName")}
            for p in (data or []) if p.get("stId")]


def ordered_reactions(pathway_stid: str, client: httpx.Client | None = None) -> list[dict]:
    """Pathway stId -> its Reaction/BlackBoxEvent steps, each in the shared engine shape
    ``{"rhea_id", "enzymes": [{"accession","name","ec"}], "substrates": [{"chebi","name",
    "smiles"}], "products": [...]}``, ordered by precedingEvent (containedEvents' list order is
    NOT the sequence -- see module docstring). Empty (grounded) for an unknown/eventless
    pathway stId (Reactome 404s); any other transport/HTTP failure propagates."""
    stid = (pathway_stid or "").strip()
    if not stid:
        return []
    try:
        events = get_json(_CONTAINED.format(stid=stid), client=client)
    except httpx.HTTPStatusError as e:
        if e.response.status_code == 404:
            return []
        raise

    cache: dict = {}
    candidate_ids = _collect_event_ids(events)

    records: dict = {}          # id -> raw Reactome reaction dict, in first-encounter order
    preceding: dict = {}        # id -> [preceding ids within this pathway's own event set]
    for eid in candidate_ids:
        data = _fetch(eid, client, cache)
        if data.get("schemaClass") not in _EVENT_SCHEMAS:
            continue
        records[eid] = data

    for eid, data in records.items():
        preceding[eid] = [p.get("dbId") for p in (data.get("precedingEvent") or [])
                          if p.get("dbId") in records]

    index = rhea_index.load_index()
    smiles_cache: dict = {}

    reactions = []
    for eid in _topo_order(list(records.keys()), preceding):
        data = records[eid]
        substrates = [_participant(r, client, cache, index, smiles_cache)
                     for r in data.get("input") or []]
        products = [_participant(r, client, cache, index, smiles_cache)
                   for r in data.get("output") or []]
        enzymes: list[dict] = []
        seen_acc = set()
        for ca in data.get("catalystActivity") or []:
            for enz in _catalyst_enzymes(ca, client, cache):
                if enz["accession"] and enz["accession"] not in seen_acc:
                    seen_acc.add(enz["accession"])
                    enzymes.append(enz)
        reactions.append({"rhea_id": _rhea_id(data), "enzymes": enzymes,
                          "substrates": substrates, "products": products})
    return reactions
