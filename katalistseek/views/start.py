"""'Start here' landing page: what KatalistSeek is, THE ONE RULE, the grounded data sources,
and a guide to the four pages. Thin — all copy lives in katalistseek.guide, rendered by
_guide_widgets."""
from ._guide_widgets import render_landing


def render() -> None:
    render_landing()
