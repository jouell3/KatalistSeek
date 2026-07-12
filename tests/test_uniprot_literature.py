import httpx
from katalistseek.clients import uniprot


def _client(entry_json):
    def handler(request):
        return httpx.Response(200, json=entry_json)
    return httpx.Client(transport=httpx.MockTransport(handler))


# Schema-correct UniProtKB entry shape (synthetic ids/titles — no real paper claimed):
_ENTRY = {
    "primaryAccession": "P00000",
    "references": [
        {"citation": {"id": "99999901", "title": "A study of the test enzyme",
                      "journal": "J Test Biol", "publicationDate": "2011",
                      "citationCrossReferences": [{"database": "PubMed", "id": "99999901"},
                                                  {"database": "DOI", "id": "10.0/x"}]}},
        {"citation": {"id": "SUB123", "title": "A submission with no PubMed id",
                      "journal": "Submitted", "publicationDate": "2009",
                      "citationCrossReferences": [{"database": "DOI", "id": "10.0/y"}]}},
    ],
}


def test_literature_refs_returns_only_pubmed_backed(monkeypatch):
    refs = uniprot.literature_refs("P00000", client=_client(_ENTRY))
    assert refs == [{"pmid": "99999901", "title": "A study of the test enzyme",
                     "journal": "J Test Biol", "year": "2011"}]


def test_literature_refs_empty_when_no_references():
    refs = uniprot.literature_refs("P00000", client=_client({"primaryAccession": "P00000"}))
    assert refs == []


def test_literature_refs_blank_accession_returns_empty():
    assert uniprot.literature_refs("  ") == []
