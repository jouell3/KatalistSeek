"""Europe PMC literature/patent search: a scannable, newest-first list for one enzyme.
Pure retrieval — every row is a live Europe PMC record; no extraction, no LLM. Calls route through
http.get_json -> the shared HTTP cache, so repeat/refined queries are cheap."""
from __future__ import annotations
import html
import re
import httpx
from urllib.parse import urlencode
from ..http import get_json

_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
_TAG_RE = re.compile(r"<[^>]+>")


def _build_query(term: str, narrow: str, patents: bool) -> str:
    q = f'TITLE_ABS:"{term}"'
    for w in (narrow or "").split():
        q += f" AND TITLE_ABS:{w}"
    if patents:
        q += ' AND (SRC:"PAT")'
    return q


def _clean_text(s: str | None) -> str:
    """Europe PMC title/abstract text carries both real markup tags (e.g. <i>) and HTML-escaped
    entities (e.g. &amp;, or a doubly-escaped &lt;i&gt;). Unescape entities first (so any escaped
    tags become real tags), then strip tags -> plain, readable text."""
    return _TAG_RE.sub("", html.unescape(s or ""))


def _best_url(r: dict) -> str:
    for u in (r.get("fullTextUrlList") or {}).get("fullTextUrl") or []:
        if u.get("availability") == "Open access" and u.get("url"):
            return u["url"]
    src, rid = r.get("source"), r.get("id")
    if src and rid:
        return f"https://europepmc.org/abstract/{src}/{rid}"
    return f"https://doi.org/{r['doi']}" if r.get("doi") else ""


def search(term: str, *, narrow: str = "", patents: bool = False, page_size: int = 25,
           cursor: str = "*", client: httpx.Client | None = None) -> dict:
    """Search Europe PMC title/abstract for `term` (+ ANDed `narrow` words, + patents), newest first.
    Blank term -> empty result with no call. Transport/HTTP errors propagate (fail loud)."""
    term = (term or "").strip()
    if not term:
        return {"hit_count": 0, "results": [], "next_cursor": None, "web_url": None}
    # Build the query string ourselves (safe=":") rather than passing a dict through get_json's
    # `params=`: httpx's default query encoder percent-encodes ":" (Europe PMC's field/value
    # separator, e.g. TITLE_ABS:"..."), which is harmless to the API but makes the resulting URL
    # unreadable/hard to eyeball-diff. Keeping ":" literal only changes formatting, not semantics.
    q = _build_query(term, narrow, patents)
    qs = urlencode({
        "query": q, "format": "json", "resultType": "core",
        "sort": "P_PDATE_D desc", "pageSize": page_size, "cursorMark": cursor}, safe=":")
    data = get_json(f"{_SEARCH}?{qs}", client=client)
    out = []
    for r in (data.get("resultList") or {}).get("result", []):
        out.append({
            "source": r.get("source"), "id": r.get("id"), "pmid": r.get("pmid"), "doi": r.get("doi"),
            "title": _clean_text(r.get("title")),
            "authors": r.get("authorString"),
            "journal": ((r.get("journalInfo") or {}).get("journal") or {}).get("title"),
            "year": r.get("pubYear"),
            "abstract": _clean_text(r.get("abstractText")),
            "is_open_access": r.get("isOpenAccess") == "Y",
            "url": _best_url(r),
        })
    nxt = data.get("nextCursorMark")
    return {"hit_count": data.get("hitCount", 0), "results": out,
            "next_cursor": nxt if nxt and nxt != cursor else None,
            "web_url": f"https://europepmc.org/search?{urlencode({'query': q})}"}
