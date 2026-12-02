"""Tissue of origin: case review of the frozen MET500 external test.

Reads the frozen run's per-patient outputs (copied into reports/ so the page works without the
Brev box): reports/origin_met500_predictions.parquet and origin_met500_contributions.parquet,
written by `te origin external` after the freeze. Nothing here refits or re-thresholds anything.
"""

import altair as alt
import pandas as pd
import streamlit as st

from tumor_evidence import paths

st.set_page_config(page_title="Origin case review", layout="wide")

BLUE, ORANGE, NEUTRAL = "#257de0", "#f47230", "#8a8a8a"
CLASSES = ["breast", "prostate", "sarcoma", "lung_nsclc", "esophagogastric"]
NAMES = {"breast": "Breast", "prostate": "Prostate", "sarcoma": "Sarcoma",
         "lung_nsclc": "Lung (NSCLC)", "esophagogastric": "Esophagus / stomach"}
FEATURED = {
    "MO_1355": "Liver biopsy, confidently called (demo pair, case 1)",
    "MO_1416": "Liver biopsy, different primary, confidently called (demo pair, case 2)",
    "MO_1536": "Liver biopsy, confident and wrong: an honest miss",
}
RULES = {
    "met": "MET500 label-free threshold (answers 80% of in-scope; pre-registered secondary)",
    "tcga": "TCGA threshold (80% coverage on TCGA; pre-registered primary)",
}


def find(name: str):
    for base in (paths.REPORTS_DIR, paths.processed_dir()):
        if (base / name).exists():
            return base / name
    return None


@st.cache_data
def load(pred_path: str, contrib_path: str | None):
    preds = pd.read_parquet(pred_path)
    contrib = pd.read_parquet(contrib_path) if contrib_path else pd.DataFrame()
    return preds, contrib


pred_path = find("origin_met500_predictions.parquet")
if pred_path is None:
    st.info("No frozen MET500 predictions yet. Run `uv run te origin external` after the freeze.")
    st.stop()
contrib_path = find("origin_met500_contributions.parquet")
preds, contrib = load(str(pred_path), str(contrib_path) if contrib_path else None)
freeze = str(preds["freeze_commit"].iloc[0])[:10]

st.title("Where did this metastasis start?")
st.caption(f"MET500 external test, frozen experiment `{freeze}`. Models trained on TCGA "
           "primaries only; nothing was tuned on MET500.")

with st.sidebar:
    rule = st.radio("Answer-or-defer rule", list(RULES), format_func=RULES.get)
    scopes = st.multiselect("Cases", ["in", "out", "other"], default=["in"],
                            format_func={"in": "In scope (5 trained types)",
                                         "out": "Out of scope (bile duct, bladder, melanoma)",
                                         "other": "Other cancers"}.get)
    organs = sorted(preds["biopsy_site"].dropna().unique())
    organ = st.selectbox("Biopsy organ", ["all", *organs],
                         index=(["all", *organs].index("liver") if "liver" in organs else 0))

review_tab, results_tab = st.tabs(["Review a case", "Results across cases"])

with review_tab:
    pool = preds[preds["scope"].isin(scopes) & preds["has_rna"]]
    if organ != "all":
        pool = pool[pool["biopsy_site"] == organ]
    if pool.empty:
        st.warning("No cases match the filters.")
        st.stop()
    featured = [s for s in FEATURED if s in set(pool["sample_id"])]
    ordered = featured + sorted(set(pool["sample_id"]) - set(featured))
    pick = st.selectbox("Case (featured first)", ordered,
                        format_func=lambda s: f"{s}  ★" if s in FEATURED else s)
    row = pool.set_index("sample_id").loc[pick]
    if pick in FEATURED:
        st.caption(FEATURED[pick])

    c1, c2, c3 = st.columns(3)
    c1.metric("Biopsy organ", str(row["biopsy_site"]).replace("_", " "))
    c2.metric("RNA library", str(row["library"]))
    c3.metric("DNA measured", "yes" if row["dna_measured"] else "no")

    def ranked(model: str) -> pd.DataFrame:
        cols = [f"p_{model}_{c}" for c in CLASSES]
        if row[cols].isna().all():
            return pd.DataFrame()
        return (pd.DataFrame({"origin": [NAMES[c] for c in CLASSES],
                              "p": [float(row[c]) for c in cols]})
                .sort_values("p", ascending=False))

    left, right = st.columns(2)
    for col, model, title, color in ((left, "rna", "RNA-only (primary)", BLUE),
                                     (right, "combined", "RNA + DNA combined", ORANGE)):
        r = ranked(model)
        col.markdown(f"**{title}**")
        if r.empty:
            col.caption("Not available for this case.")
            continue
        threshold = float(row[f"threshold_{rule}_{model}"])
        answered = float(r["p"].iloc[0]) >= threshold
        chart = alt.Chart(r).mark_bar(color=color, cornerRadiusEnd=4, height=16).encode(
            x=alt.X("p:Q", scale=alt.Scale(domain=[0, 1]), title="Probability"),
            y=alt.Y("origin:N", sort="-x", title=None,
                    axis=alt.Axis(labelOverlap=False, labelLimit=170)),
            tooltip=["origin:N", alt.Tooltip("p:Q", format=".3f")])
        rule_line = alt.Chart(pd.DataFrame({"x": [threshold]})).mark_rule(
            strokeDash=[4, 4], color=NEUTRAL).encode(x="x:Q")
        col.altair_chart((chart + rule_line).properties(height=210), width="stretch")
        verdict = (f"**Answer: {r['origin'].iloc[0]}** ({r["p"].iloc[0]:.0%} ≥ {threshold:.4g})"
                   if answered else
                   f"**Defer to review** (top {r["p"].iloc[0]:.0%} < {threshold:.4g})")
        (col.success if answered else col.warning)(verdict)

    if not contrib.empty:
        top = contrib[(contrib["sample_id"] == pick) & (contrib["model"] == "rna")]
        if len(top):
            st.markdown("**Genes pushing the RNA call** (largest contributions toward the "
                        "predicted origin)")
            st.dataframe(top[["rank", "symbol", "value", "contribution", "toward"]]
                         .round(3), hide_index=True, width="stretch")

    if st.toggle("Reveal the recorded origin", key=f"reveal::{pick}"):
        truth = NAMES.get(row["label"], str(row["group"]))
        detail = row.get("cancer_type_detailed") or ""
        msg = f"Recorded origin: **{truth}** ({detail})."
        if row["scope"] != "in":
            st.info(msg + " Not one of the 5 trained types: any confident answer is wrong.")
        elif row["pred_rna"] == row["label"]:
            st.success(msg + " RNA-only top call is correct.")
        else:
            st.error(msg + f" RNA-only top call was {NAMES[row['pred_rna']]}.")

with results_tab:
    st.markdown("Key figures from the frozen external test. Full tables: "
                "`reports/origin_external.md`.")
    figures = [
        ("origin_external_headline.png", "Top-1 accuracy: TCGA cross-validation vs MET500"),
        ("origin_external_liver.png", "Flagship: liver biopsies only (n=74)"),
        ("origin_external_by_organ.png", "Accuracy by biopsy organ"),
        ("origin_external_risk_coverage.png", "Error among answered cases vs share answered"),
        ("origin_external_out_of_scope.png", "Out-of-scope cancers answered with confidence"),
        ("origin_external_ablation.png", "Liver-gene removal (pre-specified)"),
    ]
    for i in range(0, len(figures), 2):
        cols = st.columns(2)
        for col, (name, caption) in zip(cols, figures[i:i + 2], strict=False):
            p = paths.REPORTS_DIR / name
            if p.exists():
                col.image(str(p), caption=caption, width="stretch")
