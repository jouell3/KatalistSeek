"""KatalistSeek visual theme — one CSS injection plus small HTML badge helpers.

Two responsibilities, both presentation-only (no logic, no grounded data touched):

  * inject_css()  — call once from app.py, right after st.set_page_config(). Gives the
                    app the "modern data-tool" chrome the native theme can't reach:
                    IBM Plex type, tightened page width, rounded top-nav + cards,
                    monospace identifiers, softer tinted alerts.

  * pill() / chip() — build the pill-style badges used across the views. Colours are the
                    SAME semantic hexes already defined in katalistseek.ui
                    (grounded #1a7f37 / inferred #bf8700 / unknown #57606a, etc.) — they
                    carry meaning and are never changed here, only restyled.

Selectors below use Streamlit's data-testid hooks, which can shift between releases. If a
rule stops biting after an upgrade, inspect the element and update the selector — the
values (colour, radius, font) stay the same.
"""
from __future__ import annotations
import streamlit as st

_CSS = """
<style>
  @import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600;700&family=IBM+Plex+Mono:wght@400;500;600&display=swap');

  :root{
    --ks-accent:#4f46e5; --ks-border:#e7e9ee; --ks-muted:#69707f; --ks-ink:#1b1e26;
  }

  /* Type — IBM Plex reads as technical/scientific without the default look */
  html, body, .stApp, .stApp p, .stApp label, .stApp button, .stApp input,
  .stApp textarea, .stApp select, [data-testid="stMarkdownContainer"]{
    font-family:'IBM Plex Sans', system-ui, sans-serif;
  }
  code, kbd, pre, .stCode, [data-testid="stMarkdownContainer"] code{
    font-family:'IBM Plex Mono', ui-monospace, monospace !important;
    font-size:12.5px; background:#f4f5f8; border:1px solid var(--ks-border);
    border-radius:7px; padding:1px 6px;
  }
  h1, h2, h3{ letter-spacing:-.01em; }

  /* Tighten the (wide) canvas and give it breathing room */
  .block-container{ max-width:1120px; padding-top:1.4rem; padding-bottom:4rem; }

  /* Top navigation bar (st.navigation position="top") */
  header[data-testid="stHeader"]{
    background:rgba(255,255,255,.86); backdrop-filter:saturate(180%) blur(12px);
    border-bottom:1px solid var(--ks-border);
  }

  /* Cards — st.container(border=True) */
  [data-testid="stVerticalBlockBorderWrapper"]{
    border:1px solid var(--ks-border) !important; border-radius:14px !important;
    box-shadow:0 1px 2px rgba(16,24,40,.04); background:#fff;
  }

  /* Primary button — solid indigo with a subtle lift */
  .stButton>button[kind="primary"]{
    border-radius:10px; border:none; font-weight:600; padding:.5rem 1.4rem;
    box-shadow:0 1px 2px rgba(16,24,40,.12);
  }
  .stButton>button[kind="primary"]:hover{ filter:brightness(.92); }
  .stButton>button[kind="secondary"]{ border-radius:10px; border:1px solid var(--ks-border); }

  /* Inputs / selects — 10px radius, indigo focus ring */
  .stTextInput input, .stTextArea textarea,
  .stSelectbox div[data-baseweb="select"]>div{
    border-radius:10px !important; border-color:var(--ks-border) !important;
  }
  .stTextInput input:focus, .stTextArea textarea:focus{
    border-color:var(--ks-accent) !important;
    box-shadow:0 0 0 3px color-mix(in srgb, var(--ks-accent) 18%, transparent) !important;
  }

  /* Segmented / radio + toggle pick up primaryColor automatically. */

  /* Alerts (st.success / st.warning / st.info) — rounded + softer */
  [data-testid="stAlertContainer"]{ border-radius:12px; }

  /* Dataframes — flatten to match the card system */
  [data-testid="stDataFrame"]{ border-radius:10px; }

  /* Expanders ("How to read this page", popovers) */
  [data-testid="stExpander"]{ border-radius:10px; border-color:var(--ks-border); }
</style>
"""


def inject_css() -> None:
    """Apply the KatalistSeek chrome. Idempotent — safe to call once per rerun."""
    st.markdown(_CSS, unsafe_allow_html=True)


# Streamlit's colour-markdown words -> the semantic hexes, so pill()/chip() accept either a hex
# (ui.grounding_badge etc.) or a word ("green"/"orange"/"gray", as used in discovery.py / the
# positive-control + deterministic badges). Keeps the meaning; only the rendering changes.
_WORD_HEX = {
    "green": "#1a7f37", "orange": "#b35900", "red": "#cf222e",
    "gray": "#57606a", "grey": "#57606a", "blue": "#2563eb", "violet": "#7c3aed",
}


def _resolve(color: str) -> str:
    """A hex string passes through; a Streamlit colour word maps to its semantic hex."""
    if isinstance(color, str) and color.startswith("#"):
        return color
    return _WORD_HEX.get(str(color).lower(), "#57606a")


def _tint(hex_color: str, alpha_hex: str = "1a") -> str:
    """A hex colour plus an 8-bit alpha suffix -> soft tint (e.g. #1a7f37 -> #1a7f371a)."""
    return f"{hex_color}{alpha_hex}"


def pill(label: str, color: str) -> str:
    """Inline-HTML pill badge: coloured text + dot on a soft tint of the same colour.
    `color` may be a hex (#1a7f37) or a Streamlit colour word (green/orange/gray)."""
    c = _resolve(color)
    return (
        f"<span style='display:inline-flex;align-items:center;gap:6px;"
        f"padding:3px 10px;border-radius:999px;font-size:12px;font-weight:600;"
        f"background:{_tint(c)};color:{c};vertical-align:middle'>"
        f"<span style='width:6px;height:6px;border-radius:50%;background:{c}'></span>"
        f"{label}</span>"
    )


def chip(label: str, color: str | None = None) -> str:
    """Outlined chip for status flags like reviewed / TrEMBL. `color=None` -> neutral."""
    c = _resolve(color) if color else "#69707f"
    border = f"{_tint(c, '55')}" if color else "#e7e9ee"
    return (
        f"<span style='display:inline-flex;align-items:center;padding:2px 9px;"
        f"border:1px solid {border};border-radius:999px;font-size:11.5px;font-weight:600;"
        f"color:{c};background:#fff;vertical-align:middle'>{label}</span>"
    )
