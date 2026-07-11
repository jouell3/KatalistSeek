"""KatalistSeek multipage entry: shared header + top nav. Options live in the header
(main body), not the sidebar. Each page runs independently; background jobs (ui_jobs)
carry heavy work across page switches."""
import streamlit as st
from katalistseek.views import header, start, mode1, homologues, discovery, pocket

st.set_page_config(page_title="KatalistSeek", layout="wide")
landing = st.Page(start.render, title="Start here", url_path="start", default=True)
pg = st.navigation([
    landing,
    st.Page(mode1.render, title="Mode 1 — grounded candidates", url_path="mode1"),
    st.Page(homologues.render, title="Homologue expansion (BLAST)", url_path="homologues"),
    st.Page(discovery.render, title="Discovery — novel-molecule routes", url_path="discovery"),
    st.Page(pocket.render, title="Pocket / fit-discrimination", url_path="pocket"),
], position="top")
# The landing page is a clean overview — hide the target/Run header there so it doesn't
# compete with the intro. Every working page still renders the header above its body.
# (The default page's url_path is "" at root, so compare the selected page by identity.)
if pg != landing:
    header.render()
pg.run()
