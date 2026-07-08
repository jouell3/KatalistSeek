import httpx
from katalistseek.depict import parse_participants, reaction_depiction


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


_HTMLEQ = ('<span class="participant"><a data-molid="chebi:111">alpha<i>x</i></a></span>'
           ' = <span class="participant"><a data-molid="chebi:222">beta</a>'
           '<a data-molid="chebi:333">gamma</a></span>')


def test_parse_participants_splits_sides_and_strips_tags():
    reactants, products = parse_participants(_HTMLEQ)
    assert reactants == [{"chebi": "CHEBI:111", "name": "alphax"}]
    assert products == [{"chebi": "CHEBI:222", "name": "beta"},
                        {"chebi": "CHEBI:333", "name": "gamma"}]


def test_parse_participants_bad_equation_returns_empty():
    assert parse_participants("no arrow here") == ([], [])


def _depict_handler(smiles_by_chebi):
    def handler(req):
        host, path = req.url.host, req.url.path
        if "rhea-db.org" in host:
            return httpx.Response(200, json={"results": [{"id": "999", "htmlequation": _HTMLEQ}]})
        if "ols4" in path or "ebi.ac.uk" in host:
            # infer the chebi number from the CHEBI_<n> in the path
            num = req.url.path.split("CHEBI_")[-1].split("%")[0].split("/")[0]
            smi = smiles_by_chebi.get(num)
            return httpx.Response(200, json={"annotation": {"smiles_string": [smi] if smi else []}})
        return httpx.Response(404)
    return handler


def test_reaction_depiction_classifies_drawable():
    # 111 (reactant) drawable; 222 drawable, 333 not (no SMILES) -> undrawable name kept
    handler = _depict_handler({"111": "CCO", "222": "CCC", "333": None})
    out = reaction_depiction("999", client=_client(handler))
    assert out["reactant_smiles"] == ["CCO"]
    assert out["product_smiles"] == ["CCC"]
    assert out["undrawable"] == ["gamma"]
    assert out["drawable"] is True


def test_reaction_depiction_not_drawable_when_a_side_empty():
    handler = _depict_handler({"111": None, "222": "CCC", "333": None})
    out = reaction_depiction("999", client=_client(handler))
    assert out["drawable"] is False        # no drawable reactant
    assert "alphax" in out["undrawable"]
