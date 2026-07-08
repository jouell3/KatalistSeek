"""KatalistSeek multipage entry: shared header + top nav. Options live in the header
(main body), not the sidebar. Each page runs independently; background jobs (ui_jobs)
carry heavy work across page switches."""
import streamlit as st
from katalistseek.views import header, mode1, homologues, analogues, pocket

st.set_page_config(page_title="KatalistSeek", layout="wide")
header.render()
st.navigation([
    st.Page(mode1.render, title="Mode 1 — grounded candidates", url_path="mode1", default=True),
    st.Page(homologues.render, title="Homologue expansion (BLAST)", url_path="homologues"),
    st.Page(analogues.render, title="Analogues & transformations", url_path="analogues"),
    st.Page(pocket.render, title="Pocket / fit-discrimination", url_path="pocket"),
], position="top").run()
