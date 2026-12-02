"""Streamlit entry point.

On the Brev instance:  uv run streamlit run app/Home.py   (make app, where make exists)
On your laptop:        brev port-forward <instance> -p 8501:8501   then open http://localhost:8501
"""

import json

import pandas as pd
import streamlit as st

from tumor_evidence import paths
from tumor_evidence.accel import gpu_name
from tumor_evidence.her2 import audit
from tumor_evidence.her2.build import OUTPUT_NAME

st.set_page_config(page_title="Tumor evidence", layout="wide")
st.title("Is the evidence enough?")
st.caption("HER2: which test would you run next? · Tissue of origin: coming next")


@st.cache_data
def load_table(path: str, mtime: float) -> pd.DataFrame:
    return pd.read_parquet(path)


st.sidebar.markdown(f"**GPU:** {gpu_name() or 'none (CPU)'}")

table_path = paths.processed_dir() / OUTPUT_NAME
if not table_path.exists():
    st.info("No HER2 table yet. On this machine run `uv run te fetch && uv run te her2 all`, then reload.")
    st.stop()

df = load_table(str(table_path), table_path.stat().st_mtime)
meta_path = table_path.with_suffix(".meta.json")
meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}

st.subheader("HER2 cohorts")
st.dataframe(audit.cohort_counts(df), width="stretch")

cohort = st.selectbox("Cohort", df["cohort"].unique())
units = meta.get("cohorts", {}).get(cohort, {}).get("units", {})
if units:
    st.caption(" · ".join(f"**{k}**: {v}" for k, v in units.items()))

left, right = st.columns(2)
amp_low, high_no_amp = audit.disagreement_cases(df, cohort)
left.markdown("**DNA amplified, protein lowest**")
left.dataframe(amp_low, hide_index=True, width="stretch")
right.markdown("**Protein highest, DNA not amplified**")
right.dataframe(high_no_amp, hide_index=True, width="stretch")

with st.expander("All tumors in this cohort"):
    st.dataframe(df[df["cohort"] == cohort], hide_index=True, width="stretch")
