"""Review the committed per-patient outputs of the frozen MET500 external test."""

import altair as alt
import pandas as pd
import streamlit as st

from tumor_evidence import paths
from tumor_evidence.demo_ui import BLUE, SLATE, TEAL, appearance_help, hero, read_guide
from tumor_evidence.origin.classes import IN_SCOPE as CLASSES

NAMES = {
    "breast": "Breast",
    "prostate": "Prostate",
    "sarcoma": "Sarcoma",
    "lung_nsclc": "Lung (NSCLC)",
    "esophagogastric": "Esophagus / stomach",
}
FEATURED = {
    "MO_1355": "Start with this liver biopsy. Compare the leading origin in both models.",
    "MO_1416": "Compare this biopsy with MO_1355. Both were sampled from the liver.",
    "MO_1536": "Check the leading origin and the model’s confidence, then reveal the record.",
}
RULES = {
    "met": "MET500 reference cutoff",
    "tcga": "Frozen TCGA cutoff",
}
RULE_NOTES = {
    "met": "This retrospective cutoff uses the score distribution for in-scope MET500 cases "
           "to answer about 80% of those cases. It was specified as a secondary analysis.",
    "tcga": "This cutoff was locked before external testing to answer 80% of TCGA primaries. "
            "On MET500, the RNA model answered zero in-scope cases at this cutoff.",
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


def show_ranking(row: pd.Series, model: str, rule: str, color: str) -> None:
    probabilities = [row[f"p_{model}_{origin}"] for origin in CLASSES]
    if pd.isna(probabilities).all():
        st.caption("Model output unavailable for this biopsy.")
        return
    ranking = pd.DataFrame({"origin": [NAMES[c] for c in CLASSES], "probability": probabilities})
    ranking = ranking.sort_values("probability", ascending=False).assign(rank=range(1, len(CLASSES) + 1))
    top = ranking.iloc[0]
    threshold = float(row[f"threshold_{rule}_{model}"])
    answered = top["probability"] >= threshold

    st.markdown(f"**{top['origin']}** · {top['probability']:.1%} model probability")
    chart = alt.Chart(ranking).mark_bar(cornerRadiusEnd=4, height=17).encode(
        x=alt.X("probability:Q", scale=alt.Scale(domain=[0, 1]), title="Model probability",
                axis=alt.Axis(format=".0%", tickCount=5)),
        y=alt.Y("origin:N", sort=alt.SortField("rank"), title=None,
                axis=alt.Axis(labelOverlap=False, labelLimit=170)),
        color=alt.condition("datum.rank === 1", alt.value(color), alt.value("#A7BBCB")),
        tooltip=[alt.Tooltip("origin:N", title="Origin"),
                 alt.Tooltip("probability:Q", title="Probability", format=".1%")],
    )
    line = alt.Chart(pd.DataFrame({"cutoff": [threshold]})).mark_rule(
        strokeDash=[5, 4], color=SLATE, strokeWidth=1.5
    ).encode(x=alt.X("cutoff:Q", scale=alt.Scale(domain=[0, 1])))
    st.altair_chart((chart + line).properties(height=188), width="stretch")
    if answered:
        st.info(f"**Answer** · Top score meets the {threshold:.3%} cutoff.")
    else:
        st.warning(f"**Defer to review** · Top score is below the {threshold:.3%} cutoff.")


def review_case(pool: pd.DataFrame, rule: str, contributions: pd.DataFrame) -> None:
    if pool.empty:
        st.warning("No biopsies match these filters. Choose another organ or case group.")
        return

    featured = [s for s in FEATURED if s in set(pool["sample_id"])]
    ordered = featured + sorted(set(pool["sample_id"]) - set(featured))
    pick = st.selectbox(
        "Biopsy case", ordered,
        format_func=lambda s: f"{s} · featured case" if s in FEATURED else s,
    )
    row = pool.set_index("sample_id").loc[pick]
    if pick in FEATURED:
        st.caption(FEATURED[pick])

    c1, c2, c3 = st.columns(3)
    c1.metric("Biopsy site", str(row["biopsy_site"]).replace("_", " ").capitalize())
    library = {"polyA": "Poly(A)", "capture": "Capture"}.get(row["library"], str(row["library"]))
    c2.metric("RNA library", library)
    c3.metric("DNA measured", "Yes" if row["dna_measured"] else "No")

    st.subheader("Where the models rank this tumor")
    st.caption(RULE_NOTES[rule])
    left, right = st.columns(2)
    with left.container(border=True):
        st.markdown("**RNA only** · Primary model")
        show_ranking(row, "rna", rule, TEAL)
    with right.container(border=True):
        st.markdown("**RNA + DNA** · Combined model")
        if not row["dna_measured"]:
            st.caption("The combined model falls back to RNA when DNA is unavailable.")
        show_ranking(row, "combined", rule, BLUE)

    if st.toggle("Reveal the recorded origin", key=f"origin-reveal::{pick}"):
        truth = NAMES.get(row["label"], str(row["group"]))
        detail = row.get("cancer_type_detailed")
        detail_text = f" ({detail})" if pd.notna(detail) and detail and detail != truth else ""
        msg = f"**Recorded origin** · {truth}{detail_text}."
        if row["scope"] != "in":
            st.info(msg + " This diagnosis falls outside the model’s five possible origins.")
        elif row["pred_rna"] == row["label"]:
            st.success(msg + " The RNA model’s top-ranked origin matches.")
        else:
            st.error(msg + f" The RNA model’s top-ranked origin was {NAMES[row['pred_rna']]}.")

    if not contributions.empty:
        top = contributions[(contributions["sample_id"] == pick) & (contributions["model"] == "rna")]
        if not top.empty:
            with st.expander("Which genes influenced the RNA ranking?"):
                st.write("These are the genes with the largest contributions toward the "
                         "top-ranked origin. Contribution measures the fitted model’s score change "
                         "relative to the average origin.")
                st.dataframe(
                    top[["rank", "symbol", "value", "contribution"]].round(3),
                    hide_index=True,
                    width="stretch",
                    column_config={
                        "rank": "Rank",
                        "symbol": "Gene",
                        "value": st.column_config.NumberColumn(
                            "Expression", help="Biopsy RNA expression in log2 FPKM.", format="%.3f"
                        ),
                        "contribution": "Model contribution",
                    },
                )


st.set_page_config(page_title="Origin case review", layout="wide")
hero(
    "Where did this metastasis start?",
    "Review a biopsy from a tumor that spread. Compare five possible origins and see when "
    "the models would answer or defer to review.",
    "Tissue of origin · MET500 external test",
)

pred_path = find("origin_met500_predictions.parquet")
if pred_path is None:
    st.info("Run `uv run te origin external` after the freeze to generate the case predictions.")
    st.stop()
contrib_path = find("origin_met500_contributions.parquet")
preds, contrib = load(str(pred_path), str(contrib_path) if contrib_path else None)
freeze = str(preds["freeze_commit"].iloc[0])[:10]

with st.sidebar:
    st.header("Case settings")
    st.caption("Choose a biopsy group and decide how much confidence the model needs to answer.")
    rule = st.radio("Answer-or-defer rule", list(RULES), format_func=RULES.get)
    st.caption("**MET500** uses scores from the metastatic cohort as a reference. "
               "**Frozen TCGA** applies the cutoff chosen from primary tumors.")
    scopes = st.multiselect(
        "Cancer groups", ["in", "out", "other"], default=["in"],
        format_func={"in": "In scope · 5 types", "out": "Held out · 3 types",
                     "other": "Other cancers"}.get,
    )
    st.caption("**In scope** covers the five origins the model learned. **Held out** shows "
               "bile duct, bladder, and melanoma biopsies. **Other** covers the remaining diagnoses.")
    organs = sorted(preds["biopsy_site"].dropna().unique())
    organ_choices = ["all", *organs]
    organ = st.selectbox(
        "Biopsy site", organ_choices, index=organ_choices.index("liver") if "liver" in organs else 0,
        format_func=lambda site: "All sites" if site == "all" else site.replace("_", " ").capitalize(),
    )
    st.caption("The biopsy site is where the sample was taken. The recorded origin is where the "
               "tumor began.")
appearance_help()

review_tab, results_tab = st.tabs(["Review a case", "Cohort results"])
with review_tab:
    read_guide(
        (
            ("Check the biopsy site", ("This is where the sample was taken. The tumor may have "
                                     "started somewhere else.")),
            ("Compare the rankings", ("The highlighted bar is the leading origin. The dashed line "
                                     "is the cutoff that its score must reach to answer.")),
            ("Reveal the origin", ("Compare the top-ranked origin with the recorded diagnosis. "
                                  "Try MO_1536 after your first case.")),
        ),
        "The models learned from primary tumors in TCGA. The biopsy cases here come from "
        "a separate metastatic cohort.",
    )
    pool = preds[preds["scope"].isin(scopes) & preds["has_rna"]]
    if organ != "all":
        pool = pool[pool["biopsy_site"] == organ]
    review_case(pool, rule, contrib)

with results_tab:
    st.subheader("How the RNA model performed on metastatic biopsies")
    st.caption("Frozen MET500 external test · Five trained cancer types")
    in_scope = preds[preds["scope"].eq("in") & preds["has_rna"]]
    liver = in_scope[in_scope["biopsy_site"].eq("liver")]
    overall = in_scope["pred_rna"].eq(in_scope["label"]).mean()
    liver_acc = liver["pred_rna"].eq(liver["label"]).mean()
    a, b, c = st.columns(3)
    a.metric("Top-1 accuracy", f"{overall:.1%}", help=f"The first guess was correct across {len(in_scope)} cases.")
    b.metric("Liver biopsy accuracy", f"{liver_acc:.1%}", help=f"The first guess was correct across {len(liver)} cases.")
    c.metric("Answered at frozen TCGA cutoff", f"{in_scope['answered_rna'].mean():.1%}",
             help="Share of in-scope metastases that passed the RNA answer cutoff learned on TCGA.")
    st.markdown(
        "The RNA model could often rank the correct origin first, but the cutoff chosen on "
        "primary tumors was too strict for these metastases."
    )

    with st.expander("How to read these charts", expanded=True):
        st.write(
            "**Accuracy** measures how often the top-ranked origin matches the record. "
            "**Coverage** is the share of cases the model answers. In the error-versus-coverage "
            "chart, farther left means the model answers fewer cases. Error bars are 95% "
            "intervals from resampling patients."
        )
    figures = [
        ("origin_external_headline.png", "Accuracy on TCGA primaries and MET500 metastases"),
        ("origin_external_liver.png", "Accuracy on liver biopsies"),
        ("origin_external_by_organ.png", "Accuracy by biopsy site"),
        ("origin_external_risk_coverage.png", "Error among answered cases as coverage changes"),
        ("origin_external_out_of_scope.png", "Confident answers for cancer types outside the model"),
        ("origin_external_ablation.png", "Accuracy after removing liver-associated genes"),
    ]
    for i in range(0, len(figures), 2):
        for col, (name, caption) in zip(st.columns(2), figures[i:i + 2], strict=True):
            path = paths.REPORTS_DIR / name
            if path.exists():
                with col.container(border=True):
                    st.markdown(f"**{caption}**")
                    st.image(str(path), width="stretch")
    st.caption(f"Frozen experiment {freeze}. Full analysis in `reports/origin_external.md`.")
