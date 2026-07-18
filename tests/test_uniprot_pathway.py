import pytest
import httpx
from katalistseek.clients.uniprot import pathway_annotation, enzymes_in_pathway


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


_ENTRY_WITH_PATHWAY = {
    "comments": [{
        "commentType": "PATHWAY",
        "texts": [{"value": "Secondary metabolite biosynthesis; flavonoid biosynthesis"}],
    }],
    "organism": {"taxonId": 3702, "scientificName": "Arabidopsis thaliana"},
}

_ENTRY_WITH_STEP_PATHWAY = {
    "comments": [{
        "commentType": "PATHWAY",
        "texts": [{"value": "Carbohydrate degradation; glycolysis; "
                             "pyruvate from D-glyceraldehyde 3-phosphate: step 1/5"}],
    }],
    "organism": {"taxonId": 9606, "scientificName": "Homo sapiens"},
}

_ENTRY_NO_PATHWAY = {
    "comments": [],
    "organism": {"taxonId": 3702, "scientificName": "Arabidopsis thaliana"},
}

_SEARCH_RESULTS = {"results": [
    {
        "primaryAccession": "X11111",
        "proteinDescription": {"recommendedName": {
            "fullName": {"value": "test enzyme one"},
            "ecNumbers": [{"value": "1.1.1.1"}]}},
        "genes": [{"geneName": {"value": "gene1"}}],
    },
    {
        "primaryAccession": "X22222",
        "proteinDescription": {"recommendedName": {
            "fullName": {"value": "test enzyme two"},
            "ecNumbers": [{"value": "2.2.2.2"}]}},
        "genes": [{"geneName": {"value": "gene2"}}],
    },
]}


def test_pathway_annotation_parses_leaf_term_and_organism():
    out = pathway_annotation("X99999", client=_client(
        lambda r: httpx.Response(200, json=_ENTRY_WITH_PATHWAY)))
    assert out == {
        "pathways": ["flavonoid biosynthesis"],
        "taxon_id": "3702",
        "organism": "Arabidopsis thaliana",
    }


def test_pathway_annotation_strips_unipathway_step_qualifier():
    """A UniPathway step-annotated comment (e.g. GAPDH's own '...: step 1/5') names the
    enzyme's specific reaction, not the shared pathway every glycolysis member carries —
    the grouping term is the segment before the step qualifier ('glycolysis')."""
    out = pathway_annotation("X99999", client=_client(
        lambda r: httpx.Response(200, json=_ENTRY_WITH_STEP_PATHWAY)))
    assert out["pathways"] == ["glycolysis"]
    assert out["taxon_id"] == "9606"


def test_pathway_annotation_no_pathway_comment_returns_empty_list():
    out = pathway_annotation("X99999", client=_client(
        lambda r: httpx.Response(200, json=_ENTRY_NO_PATHWAY)))
    assert out == {
        "pathways": [],
        "taxon_id": "3702",
        "organism": "Arabidopsis thaliana",
    }


def test_pathway_annotation_empty_accession_returns_empty():
    out = pathway_annotation("", client=_client(lambda r: httpx.Response(200, json={})))
    assert out == {"pathways": [], "taxon_id": None, "organism": None}


def test_enzymes_in_pathway_builds_query_and_maps_results():
    def handler(req):
        query = req.url.params.get("query") or ""
        assert 'cc_pathway:"flavonoid biosynthesis"' in query
        assert "organism_id:3702" in query
        assert "reviewed:true" in query
        return httpx.Response(200, json=_SEARCH_RESULTS)

    out = enzymes_in_pathway("flavonoid biosynthesis", "3702", client=_client(handler))
    assert out == [
        {"accession": "X11111", "protein_name": "test enzyme one", "ec": "1.1.1.1", "gene": "gene1"},
        {"accession": "X22222", "protein_name": "test enzyme two", "ec": "2.2.2.2", "gene": "gene2"},
    ]


def test_enzymes_in_pathway_empty_pathway_returns_empty():
    out = enzymes_in_pathway("", "3702", client=_client(lambda r: httpx.Response(200, json={})))
    assert out == []


def test_enzymes_in_pathway_empty_taxon_id_returns_empty():
    out = enzymes_in_pathway("flavonoid biosynthesis", "", client=_client(lambda r: httpx.Response(200, json={})))
    assert out == []


def test_enzymes_in_pathway_genuine_empty_returns_empty_list():
    out = enzymes_in_pathway("flavonoid biosynthesis", "3702",
                              client=_client(lambda r: httpx.Response(200, json={"results": []})))
    assert out == []


@pytest.mark.live
def test_pathway_annotation_live_chi():
    out = pathway_annotation("P41088")
    assert out["pathways"] == ["flavonoid biosynthesis"]


@pytest.mark.live
def test_enzymes_in_pathway_live_flavonoid_arabidopsis():
    out = enzymes_in_pathway("flavonoid biosynthesis", "3702")
    assert len(out) >= 10
