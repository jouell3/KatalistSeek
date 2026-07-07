import httpx
from katalistseek.clients.rhea import chebi_variants


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_chebi_variants_extracts_all_chebi_sources():
    def handler(req):
        # Synthetic UniChem connectivity response: two ChEBI forms + a non-ChEBI source.
        return httpx.Response(200, json={"sources": [
            {"shortName": "chebi", "compoundId": "99998"},
            {"shortName": "chebi", "compoundId": "99999"},
            {"shortName": "pubchem", "compoundId": "12345"},
        ]})
    out = chebi_variants("CCO", client=_client(handler))
    assert out == ["CHEBI:99998", "CHEBI:99999"]


def test_chebi_variants_empty_when_unparseable():
    assert chebi_variants("not-a-smiles!!", client=_client(lambda r: httpx.Response(200, json={}))) == []


def test_chebi_variants_prefixed_and_lowercase_deduped():
    """A prefixed 'CHEBI:50202' and a lowercase 'chebi:50202' are the same connectivity
    form; they must collapse to exactly one canonical 'CHEBI:50202' entry — not
    'CHEBI:CHEBI:50202' and not a stale lowercase form."""
    def handler(req):
        return httpx.Response(200, json={"sources": [
            {"shortName": "chebi", "compoundId": "CHEBI:50202"},
            {"shortName": "chebi", "compoundId": "chebi:50202"},  # lowercase duplicate
        ]})
    out = chebi_variants("CCO", client=_client(handler))
    assert out == ["CHEBI:50202"]


def test_chebi_variants_empty_when_no_chebi_match():
    def handler(req):
        return httpx.Response(200, json={"sources": [{"shortName": "pubchem", "compoundId": "1"}]})
    assert chebi_variants("CCO", client=_client(handler)) == []
