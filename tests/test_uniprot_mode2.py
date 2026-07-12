import httpx
from katalistseek.clients import uniprot

def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))

_SEARCH_JSON = {"results": [
    {"primaryAccession": "P41088",
     "proteinDescription": {"recommendedName": {"fullName": {"value": "Chalcone--flavonone isomerase"},
                                                 "ecNumbers": [{"value": "5.5.1.6"}]}},
     "organism": {"scientificName": "Arabidopsis thaliana"},
     "entryType": "UniProtKB reviewed (Swiss-Prot)"}]}

_ENTRY_JSON_CATALYTIC = {
    "comments": [
        # NOTE: the live UniProt REST API returns commentType with a SPACE ("CATALYTIC ACTIVITY"),
        # not an underscore. Fixtures must mirror the real API or they validate a bug into place.
        {"commentType": "CATALYTIC ACTIVITY",
         "reaction": {"name": "a chalcone = a flavanone",
                      "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:11148"},
                                                  {"database": "ChEBI", "id": "CHEBI:23086"}],
                      "ecNumber": "5.5.1.6"}}]}

_ENTRY_JSON_SUMMARY = {
    "primaryAccession": "P41088",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "Chalcone--flavonone isomerase"},
                                               "ecNumbers": [{"value": "5.5.1.6"}]}},
    "organism": {"scientificName": "Arabidopsis thaliana"},
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
    "sequence": {"length": 222}}


def test_search_enzymes_returns_grounded_candidates():
    def handler(req):
        assert "search" in req.url.path
        return httpx.Response(200, json=_SEARCH_JSON)
    out = uniprot.search_enzymes("chalcone isomerase", client=_client(handler))
    assert len(out) == 1
    c = out[0]
    assert c["accession"].value == "P41088" and c["accession"].label == "grounded"
    assert c["protein_name"] == "Chalcone--flavonone isomerase"
    assert c["ec"].value == "5.5.1.6" and c["organism"] == "Arabidopsis thaliana" and c["reviewed"] is True

def test_search_enzymes_empty_query_no_call():
    out = uniprot.search_enzymes("   ", client=_client(lambda r: httpx.Response(500)))
    assert out == []

def test_resolve_accession_matches_accession_pattern():
    assert uniprot.resolve_accession("P41088") == "P41088"
    assert uniprot.resolve_accession("  q9sln5 ") == "Q9SLN5"      # trims + uppercases
    assert uniprot.resolve_accession("A0A0H3KZS3") == "A0A0H3KZS3"
    assert uniprot.resolve_accession("chalcone isomerase") is None
    assert uniprot.resolve_accession("") is None

def test_catalytic_reactions_parses_rhea_equation():
    out = uniprot.catalytic_reactions("P41088", client=_client(lambda r: httpx.Response(200, json=_ENTRY_JSON_CATALYTIC)))
    assert out == [{"rhea_id": "RHEA:11148", "equation": "a chalcone = a flavanone", "ec": "5.5.1.6"}]

def test_catalytic_reactions_empty_when_none():
    out = uniprot.catalytic_reactions("P00000", client=_client(lambda r: httpx.Response(200, json={"comments": []})))
    assert out == []

def test_catalytic_reactions_accepts_underscore_comment_type():
    # Regression guard: the live API uses "CATALYTIC ACTIVITY" (space); we normalise underscores
    # too, so an underscore variant must still parse (never silently return []).
    entry = {"comments": [{"commentType": "CATALYTIC_ACTIVITY",
                           "reaction": {"name": "a = b",
                                        "reactionCrossReferences": [{"database": "Rhea", "id": "RHEA:1"}],
                                        "ecNumber": "1.1.1.1"}}]}
    out = uniprot.catalytic_reactions("P0", client=_client(lambda r: httpx.Response(200, json=entry)))
    assert out == [{"rhea_id": "RHEA:1", "equation": "a = b", "ec": "1.1.1.1"}]

def test_entry_summary_grounded_record():
    s = uniprot.entry_summary("P41088", client=_client(lambda r: httpx.Response(200, json=_ENTRY_JSON_SUMMARY)))
    assert s["accession"] == "P41088" and s["protein_name"] == "Chalcone--flavonone isomerase"
    assert s["ec"] == "5.5.1.6" and s["organism"] == "Arabidopsis thaliana"
    assert s["reviewed"] is True and s["sequence_length"] == 222

def test_entry_summary_missing_returns_none():
    s = uniprot.entry_summary("NOPE", client=_client(lambda r: httpx.Response(404)))
    assert s is None
