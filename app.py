"""KatalistSeek multipage entry: shared header + top nav. Options live in the header
(main body), not the sidebar. Each page runs independently; background jobs (ui_jobs)
carry heavy work across page switches."""
import streamlit as st
from katalistseek.views import (header, start, mode1, homologues, discovery, pocket, enzyme,
                                enzyme_pocket, discovery_mode2)
from katalistseek.views.theme import inject_css
from katalistseek.http import enable_http_cache

st.set_page_config(page_title="KatalistSeek", layout="wide")
inject_css()          # visual theme (chrome the native config.toml can't reach); presentation-only
enable_http_cache()   # persistent API-response cache (always on for the app; model calls excluded)
landing = st.Page(start.render, title="Start here", url_path="start", default=True)
enzyme_page = st.Page(enzyme.render, title="Enzyme scope", url_path="enzyme")
enzyme_pocket_page = st.Page(enzyme_pocket.render, title="Pocket viewer", url_path="enzyme-pocket")
mode2_disc_page = st.Page(discovery_mode2.render, title="Mode 2 Discovery", url_path="mode2-discovery")
pg = st.navigation({
    "": [landing],
    "Mode 1 — from a molecule": [
        st.Page(mode1.render, title="Mode 1 — grounded candidates", url_path="mode1"),
        st.Page(homologues.render, title="Homologue expansion (BLAST)", url_path="homologues"),
        st.Page(discovery.render, title="Discovery — novel-molecule routes", url_path="discovery"),
        st.Page(pocket.render, title="Pocket / fit-discrimination", url_path="pocket"),
    ],
    "Mode 2 — from an enzyme": [enzyme_page, enzyme_pocket_page, mode2_disc_page],
}, position="top")
# The landing page and every Mode-2 page carry their own intro/input, so the Mode-1
# target/Run header is hidden on them; every Mode-1 page still renders it above its body.
if pg not in (landing, enzyme_page, enzyme_pocket_page, mode2_disc_page):
    header.render()
pg.run()
