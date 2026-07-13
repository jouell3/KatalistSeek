import httpx
from katalistseek.clients import rhea

_HTML = ('<span class="reaction"><span class="s"><a data-molid="chebi:15605">flavan-4-ol</a> + '
         '<a data-molid="chebi:58349">NADP(+)</a></span> = <span class="s">'
         '<a data-molid="chebi:15606">flavanone</a> + <a data-molid="chebi:57783">NADPH</a> + '
         '<a data-molid="chebi:15378">H(+)</a></span></span>')

def _client(capture):
    def h(req):
        capture["url"] = str(req.url)
        return httpx.Response(200, json={"results": [{"id": 11228, "htmlequation": _HTML}]})
    return httpx.Client(transport=httpx.MockTransport(h))

def test_substrate_side_returns_left_chebis():
    cap = {}
    out = rhea.substrate_side_chebis("RHEA:11228", client=_client(cap))
    assert out == ["CHEBI:15605", "CHEBI:58349"]          # left side only (product side excluded)
    assert ("RHEA:11228" in cap["url"] or "RHEA%3A11228" in cap["url"])   # httpx encodes ":"
    assert "htmlequation" in cap["url"]

def test_substrate_side_blank_and_no_match():
    assert rhea.substrate_side_chebis("") == []
    c = httpx.Client(transport=httpx.MockTransport(lambda r: httpx.Response(200, json={"results": []})))
    assert rhea.substrate_side_chebis("RHEA:999", client=c) == []


def test_reaction_chebis_returns_both_sides():
    left, right = rhea.reaction_chebis("RHEA:11228", client=_client({}))
    assert left == ["CHEBI:15605", "CHEBI:58349"]                 # substrate side (left)
    assert right == ["CHEBI:15378", "CHEBI:15606", "CHEBI:57783"] # product side (right)
    assert rhea.reaction_chebis("") == ([], [])


def test_reactions_for_ec():
    cap = {}
    def h(req):
        cap["url"] = str(req.url)
        return httpx.Response(200, json={"results": [{"id": 79891}, {"id": 80007}]})
    c = httpx.Client(transport=httpx.MockTransport(h))
    assert rhea.reactions_for_ec("5.5.1.6", client=c) == ["RHEA:79891", "RHEA:80007"]
    assert "ec:5.5.1.6" in cap["url"] or "ec%3A5.5.1.6" in cap["url"]
    assert rhea.reactions_for_ec("") == []
