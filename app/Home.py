"""Streamlit entry point.

On the Brev instance:  uv run streamlit run app/Home.py   (make app, where make exists)
On your laptop:        brev port-forward <instance> -p 8501:8501   then open http://localhost:8501
"""

import json

import pandas as pd
import streamlit as st

from tumor_evidence import paths
from tumor_evidence.demo_ui import appearance_help, hero
from tumor_evidence.her2 import audit
from tumor_evidence.her2.build import OUTPUT_NAME

st.set_page_config(page_title="Tumor Evidence", layout="wide")
hero(
    "Tumor Evidence",
    "A multi-omics research project that uses DNA, RNA, and protein measurements to study "
    "decisions about breast tumors and metastatic biopsies.",
    "Cancer research · Public patient cohorts",
)

with st.sidebar:
    st.header("Start here")
    st.caption("Use the page list above to open a demo. Each has a case walkthrough "
               "and a cohort results tab.")
    st.markdown("**HER2 replay** · See what changes when you reveal another assay.")
    st.markdown("**Origin case review** · Compare predictions about where a tumor started.")
appearance_help()

st.subheader("Project aim")
st.write(
    "Find out when another molecular test improves a model’s decision, and how reliably "
    "a model trained on primary tumors can answer questions about tumors that have spread."
)

left, right = st.columns(2)
with left.container(border=True):
    st.subheader("Which HER2 test would you run next?")
    st.write(
        "HER2 is a protein whose level helps classify breast tumors. Start with DNA copy "
        "number, then reveal RNA or protein to see whether the model’s HER2 call changes."
    )
    st.page_link("pages/1_HER2_replay.py", label="Open HER2 replay",
                 icon=":material/arrow_forward:")
with right.container(border=True):
    st.subheader("Where did this metastasis start?")
    st.write(
        "A tumor can spread to an organ far from where it began. Compare two models’ rankings "
        "for a biopsy and see whether their scores meet the cutoff to give an answer."
    )
    st.page_link("pages/2_Origin_case_review.py", label="Open origin case review",
                 icon=":material/arrow_forward:")

st.subheader("How it works")
data, replay, check = st.columns(3)
data.markdown(
    "**Learn from TCGA**  \n"
    "Both experiments fit models on primary tumors with recorded diagnoses. Each experiment "
    "then tests its models on a separate cohort."
)
replay.markdown(
    "**Replay real cases**  \n"
    "Use CPTAC breast tumors to explore HER2 or MET500 biopsies to explore metastatic origin. "
    "Open the study record after you inspect the model output."
)
check.markdown(
    "**See what holds up**  \n"
    "The results tabs show agreement with recorded labels, how often the models answer, "
    "and performance across patient groups."
)
st.caption("A research demo using precomputed predictions from public cohorts.")


@st.cache_data
def load_table(path: str, mtime: float) -> pd.DataFrame:
    return pd.read_parquet(path)


table_path = paths.processed_dir() / OUTPUT_NAME
if not table_path.exists():
    st.caption("HER2 cohort tables require the processed data. Run "
               "`uv run te fetch && uv run te her2 all` on the app host to load them.")
    st.stop()

df = load_table(str(table_path), table_path.stat().st_mtime)
meta_path = table_path.with_suffix(".meta.json")
meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}

with st.expander("Explore the HER2 cohort data"):
    st.dataframe(audit.cohort_counts(df), width="stretch")
    cohort = st.selectbox("Cohort", df["cohort"].unique())
    units = meta.get("cohorts", {}).get(cohort, {}).get("units", {})
    if units:
        st.caption(" · ".join(f"**{k}** {v}" for k, v in units.items()))

    left, right = st.columns(2)
    amp_low, high_no_amp = audit.disagreement_cases(df, cohort)
    left.markdown("**Amplified DNA, lowest protein**")
    left.dataframe(amp_low, hide_index=True, width="stretch")
    right.markdown("**Highest protein, DNA unamplified**")
    right.dataframe(high_no_amp, hide_index=True, width="stretch")
    st.markdown("**All tumors in this cohort**")
    st.dataframe(df[df["cohort"] == cohort], hide_index=True, width="stretch")
