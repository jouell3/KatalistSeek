import httpx
from katalistseek.http import get_json, post_json, get_text, post_form


def _client(handler):
    return httpx.Client(transport=httpx.MockTransport(handler))


def test_get_json_returns_parsed_body():
    def handler(req):
        assert req.method == "GET"
        return httpx.Response(200, json={"ok": True})
    assert get_json("https://x.test/a", client=_client(handler)) == {"ok": True}


def test_post_json_sends_body_and_parses():
    def handler(req):
        assert req.method == "POST"
        return httpx.Response(200, json={"echo": "hi"})
    assert post_json("https://x.test/a", {"q": "hi"}, client=_client(handler)) == {"echo": "hi"}


def test_get_text_returns_raw():
    def handler(req):
        return httpx.Response(200, text="RAW")
    assert get_text("https://x.test/a", client=_client(handler)) == "RAW"


def test_post_form_returns_raw():
    def handler(req):
        assert b"a=1" in req.content
        return httpx.Response(200, text="jobid-123")
    assert post_form("https://x.test/run", {"a": "1"}, client=_client(handler)) == "jobid-123"


def test_raises_on_http_error():
    def handler(req):
        return httpx.Response(500, text="boom")
    try:
        get_json("https://x.test/a", client=_client(handler))
        assert False, "expected HTTPStatusError"
    except httpx.HTTPStatusError:
        pass
