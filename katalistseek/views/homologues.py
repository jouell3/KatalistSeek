import streamlit as st


def render():
    if not st.session_state.get("dossier"):
        st.info("Enter a molecule and click Run.")
        return
    st.write("homologues page — under construction")   # replaced in Task 6
