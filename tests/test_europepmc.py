import httpx
from katalistseek.clients import europepmc


_CORE = {
    "hitCount": 632, "nextCursorMark": "AoJ==",
    "resultList": {"result": [
        {"source": "MED", "id": "40000001", "pmid": "40000001", "doi": "10.0/x",
         "title": "Type I <i>chalcone</i> isomerase &amp; fold",
         "authorString": "Doe J, Roe R.", "pubYear": "2026",
         "journalInfo": {"journal": {"title": "J Test Bot"}},
         "abstractText": "A study of the &lt;i&gt;enzyme&lt;/i&gt;.", "isOpenAccess": "Y",
         "fullTextUrlList": {"fullTextUrl": [
             {"availability": "Subscription required", "url": "https://doi.org/10.0/x"},
             {"availability": "Open access", "url": "https://europepmc.org/articles/PMC1"}]}},
        {"source": "MED", "id": "40000002", "pmid": "40000002", "doi": None,
         "title": "Second paper", "authorString": "Smith A.", "pubYear": "2025",
         "journalInfo": {"journal": {"title": "J Two"}}, "abstractText": "", "isOpenAccess": "N",
         "fullTextUrlList": {"fullTextUrl": []}},
    ]},
}


def _client(capture):
    def handler(req):
        capture["url"] = str(req.url)
        return httpx.Response(200, json=_CORE)
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_search_maps_results_and_query_and_sort():
    cap = {}
    out = europepmc.search("chalcone isomerase", client=_client(cap))
    assert out["hit_count"] == 632 and out["next_cursor"] == "AoJ=="
    r0 = out["results"][0]
    assert r0["title"] == "Type I chalcone isomerase & fold"          # HTML unescaped
    assert r0["abstract"] == "A study of the enzyme."                  # entities unescaped
    assert r0["is_open_access"] is True
    assert r0["url"] == "https://europepmc.org/articles/PMC1"          # prefers Open access
    # second result: no OA link -> europepmc record url
    assert out["results"][1]["url"] == "https://europepmc.org/abstract/MED/40000002"
    assert 'TITLE_ABS:"chalcone isomerase"' in cap["url"] or 'TITLE_ABS:%22chalcone+isomerase%22' in cap["url"]
    assert "P_PDATE_D+desc" in cap["url"] or "P_PDATE_D%20desc" in cap["url"]  # sort present


def test_search_narrow_and_patents_build_query():
    cap = {}
    europepmc.search("chalcone isomerase", narrow="crystal structure", patents=True, client=_client(cap))
    assert "AND+TITLE_ABS:crystal" in cap["url"] or "AND%20TITLE_ABS:crystal" in cap["url"]
    assert "structure" in cap["url"]
    assert 'SRC:%22PAT%22' in cap["url"] or 'SRC:"PAT"' in cap["url"]


def test_search_blank_term_no_call():
    out = europepmc.search("   ")
    assert out == {"hit_count": 0, "results": [], "next_cursor": None, "web_url": None}


def test_search_returns_europepmc_web_url():
    cap = {}
    out = europepmc.search("chalcone isomerase", client=_client(cap))
    assert out["web_url"].startswith("https://europepmc.org/search?query=")
    assert "chalcone" in out["web_url"]
