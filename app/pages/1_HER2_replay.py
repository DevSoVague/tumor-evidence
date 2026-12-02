"""HER2 replay: DNA first, then reveal RNA or protein, then the clinical answer.

Reads data/processed/her2_oof.parquet and reports/her2_frontier.csv, both written by
`te her2 benchmark`. Probabilities come from models trained on TCGA (out-of-fold for TCGA
tumors, refit on all TCGA for the CPTAC replay), so no shown tumor was seen in training.
"""

import altair as alt
import pandas as pd
import streamlit as st

from tumor_evidence import paths
from tumor_evidence.demo_ui import AMBER, BLUE, SLATE, TEAL, appearance_help, hero, read_guide
from tumor_evidence.her2.benchmark import pick_band

st.set_page_config(page_title="HER2 replay", layout="wide")

PURPLE = "#7156A7"
ASSAY_LABEL_BY_MODEL = {"D": "DNA", "DR": "DNA + RNA", "DP": "DNA + protein",
                        "DRP": "DNA + RNA + protein"}
FEATURED = {
    "X11BR019": "The DNA-only score is close to the decision line. Try revealing protein.",
    "X09BR004": "This tumor has a high DNA amplification call. Compare what each assay adds.",
    "X09BR007": "Compare all three assays, then check how the model's call matches the record.",
}
ASSAY_LABEL = {"": "DNA", "R": "DNA + RNA", "P": "DNA + protein", "RP": "DNA + RNA + protein"}
PROB_COLUMN = {"": "p_D", "R": "p_DR", "P": "p_DP", "RP": "p_DRP"}

hero(
    "Which HER2 test would you run next?",
    "Start with a breast tumor’s ERBB2 DNA result, then see how RNA or protein changes the "
    "model’s estimate of clinical HER2 status.",
    "HER2 assay replay · CPTAC and TCGA",
)


@st.cache_data
def load(oof_path: str, frontier_path: str, mtime: float):
    return pd.read_parquet(oof_path), pd.read_csv(frontier_path)


with st.sidebar:
    st.header("Replay settings")
    st.caption("Choose which tumors to replay and which clinical labels the model learned from.")
    split = st.radio(
        "Cohort",
        ["cptac_replay", "tcga_cv"],
        format_func={"cptac_replay": "CPTAC · external replay",
                     "tcga_cv": "TCGA · held-out folds"}.get,
    )
    st.caption("**CPTAC** is a separate study. In **TCGA**, each tumor is scored by a model "
               "trained on other patients.")
    label_set = st.radio(
        "Training labels",
        ["strict", "original"],
        format_func={"strict": "Strict", "original": "Original"}.get,
    )
    st.caption("**Strict** requires consistent clinical records with quantitative support. "
               "**Original** uses all definite TCGA labels.")
appearance_help()

oof_path = paths.processed_dir() / "her2_oof.parquet"
frontier_path = paths.REPORTS_DIR / "her2_frontier.csv"
if not (oof_path.exists() and frontier_path.exists()):
    st.info("No benchmark yet. On this machine run `uv run te her2 benchmark`, then reload.")
    st.stop()
oof, frontier = load(str(oof_path), str(frontier_path), oof_path.stat().st_mtime)

all_usable = frontier[(frontier["label_set"] == label_set)
                      & (frontier["subset"] == "all usable tumors")]
band = pick_band(all_usable)
tumors = oof[(oof["split"] == split) & (oof["label_set"] == label_set)].reset_index(drop=True)

replay_tab, results_tab = st.tabs(["Replay a tumor", "Results across tumors"])

# ------------------------------------------------------------------ replay
with replay_tab:
    read_guide(
        (
            ("Start with DNA", "Pick a tumor and read its DNA-only bar."),
            ("Reveal another assay", ("Reveal RNA or protein. Each new bar uses all the "
                                     "evidence you’ve opened so far.")),
            ("Compare with the record", ("Open the clinical answer and see whether the model’s "
                                        "latest call agrees.")),
        ),
        "The dashed line is the model’s 50% decision cutoff. Each assay value is scaled within "
        "its study. A score of 0 is typical for that cohort.",
    )
    tumors["uncertainty"] = 0.5 - (tumors["p_D"] - 0.5).abs()
    featured = [t for t in FEATURED if t in set(tumors["patient_id"])]
    ordered = featured + [
        t for t in tumors.sort_values("uncertainty", ascending=False)["patient_id"]
        if t not in featured
    ]
    pick = st.selectbox(
        "Tumor",
        ordered,
        format_func=lambda t: f"{t} · featured case" if t in FEATURED else t,
        help="Featured cases appear first. The other cases are ordered by DNA-only uncertainty.",
    )
    row = tumors.set_index("patient_id").loc[pick]
    if pick in FEATURED:
        st.caption(FEATURED[pick])

    # `revealed` keeps click order ("P" then "R" -> "PR"); callbacks run before the rerun, so
    # button states and the answer toggle are already up to date when the page redraws.
    key = f"revealed::{split}::{label_set}::{pick}"
    answer_key = f"answer::{key}"
    st.session_state.setdefault(key, "")
    st.session_state.setdefault(answer_key, False)

    def reveal(assay: str) -> None:
        if assay not in st.session_state[key]:
            st.session_state[key] += assay

    def start_over() -> None:
        st.session_state[key] = ""
        st.session_state[answer_key] = False

    revealed: str = st.session_state[key]
    st.subheader("Assay evidence")
    c1, c2, c3 = st.columns(3)
    c1.button("RNA revealed" if "R" in revealed else "Reveal RNA",
              key="reveal-rna", disabled="R" in revealed, on_click=reveal, args=("R",),
              width="stretch")
    c2.button("Protein revealed" if "P" in revealed else "Reveal protein",
              key="reveal-protein", disabled="P" in revealed, on_click=reveal, args=("P",),
              width="stretch")
    c3.button("Start over", on_click=start_over, width="stretch")
    measures = [("DNA", "z_dna", True), ("RNA", "z_rna", "R" in revealed),
                ("protein", "z_protein", "P" in revealed)]
    cols = st.columns(3)
    for col, (name, field, shown) in zip(cols, measures, strict=True):
        col.metric(f"ERBB2 {name} · cohort z-score", f"{row[field]:+.2f}" if shown else "Hidden")
    st.caption(f"GISTIC2 DNA call {int(row['dna_call'])}. A call of 2 means high-level amplification.")

    # Probability path: one bar per stage revealed so far, in reveal order.
    stages = [""] + ([revealed[0]] if revealed else []) + (["RP"] if len(revealed) == 2 else [])
    current = stages[-1]  # "", "R", "P" or "RP": the model for everything seen so far
    p_current = float(row[PROB_COLUMN[current]])
    call = "positive" if p_current >= 0.5 else "negative"
    path = pd.DataFrame({
        "stage": [ASSAY_LABEL[s] for s in stages],
        "order": range(len(stages)),
        "p": [float(row[PROB_COLUMN[s]]) for s in stages],
    })
    st.subheader("How the model’s call changes")
    st.markdown(f"**{p_current:.1%} estimated probability of HER2-positive** · "
                f"Current model call **{call}**")
    bars = alt.Chart(path).mark_bar(color=TEAL, cornerRadiusEnd=4, height=18).encode(
        x=alt.X("p:Q", scale=alt.Scale(domain=[0, 1]), title="Probability of HER2-positive",
                axis=alt.Axis(format=".0%", tickCount=5)),
        y=alt.Y("stage:N", sort=alt.SortField("order"), title=None,
                axis=alt.Axis(labelLimit=220, labelOverlap=False)),
        tooltip=[alt.Tooltip("stage:N", title="Assays"), alt.Tooltip("p:Q", format=".1%", title="Estimate")],
    )
    labels = bars.mark_text(align="left", dx=6).encode(
        text=alt.Text("p:Q", format=".0%"),
        x=alt.X("p:Q", scale=alt.Scale(domain=[0, 1])),
        color=alt.value("currentColor"),
    ).transform_filter("datum.p <= 0.85")
    inside_labels = bars.mark_text(align="right", dx=-6, color="#FFFFFF").encode(
        text=alt.Text("p:Q", format=".0%"),
    ).transform_filter("datum.p > 0.85")
    threshold = alt.Chart(pd.DataFrame({"x": [0.5]})).mark_rule(
        strokeDash=[4, 4], color=SLATE
    ).encode(x="x:Q")
    st.altair_chart((bars + labels + inside_labels + threshold).properties(height=40 + 36 * len(stages)),
                    width="stretch")

    p_d = float(row["p_D"])
    if abs(p_d - 0.5) < band:
        first = "RNA" if row["choice"] == "R" else "protein"
        advice = (f"The DNA-only estimate is within {band * 100:.0f} percentage points of 50%. "
                  f"Reveal **{first}** first.")
    else:
        advice = (f"The DNA-only estimate is outside the {0.5-band:.0%} to {0.5+band:.0%} band. "
                  "Stop after DNA.")
    st.info(f"**What the study’s test policy would do.** {advice}")

    if st.toggle("Reveal the clinical answer", key=answer_key):
        truth = row["her2_status"]
        source = row.get("her2_decided_by")
        decided = source if pd.notna(source) and source else "clinical record"
        message = (f"**Clinical record** · HER2-{truth} ({decided}). "
                   f"**Model** · HER2-{call}.")
        (st.success if call == truth else st.warning)(message)

# ------------------------------------------------------------------ results
with results_tab:
    st.subheader("How many extra tests are worth running?")
    subsets = sorted(frontier.loc[frontier["label_set"] == label_set, "subset"].unique(),
                     key=lambda s: s != "all usable tumors")
    subset = st.selectbox("TCGA tumors scored", subsets)
    f = frontier[(frontier["label_set"] == label_set) & (frontier["subset"] == subset)].copy()
    n, n_pos = int(f["n"].iloc[0]), int(f["n_pos"].iloc[0])
    st.markdown(
        "**Read up** for better agreement with the clinical labels and **left** for fewer "
        "additional tests. Balanced accuracy gives equal weight to how often the model correctly "
        "calls positive and negative cases. Each colored line shows a policy as its uncertainty "
        "band widens."
    )

    adaptive = f[f["band"].notna()].copy()
    adaptive["policy"] = (adaptive["strategy"].str.replace("adaptive: ", "", regex=False)
                          .replace({"choose": "Choose assay per tumor"}))
    fixed = f[f["band"].isna()].copy()
    fixed["policy"] = "fixed strategy"

    domain = ["Choose assay per tumor", "RNA first", "protein first", "fixed strategy"]
    color = alt.Color("policy:N", scale=alt.Scale(domain=domain,
                      range=[TEAL, BLUE, AMBER, SLATE]),
                      legend=alt.Legend(title=None, orient="bottom", columns=2))
    x = alt.X("assays:Q", title="Average extra assays after DNA", scale=alt.Scale(domain=[0, 2]),
              axis=alt.Axis(values=[0, 0.5, 1, 1.5, 2]))
    y = alt.Y("bal_acc:Q", title="Balanced accuracy vs. clinical label",
              scale=alt.Scale(zero=False), axis=alt.Axis(format=".0%", tickCount=5))
    tip = [alt.Tooltip("strategy:N"), alt.Tooltip("band:Q", format=".2f"),
           alt.Tooltip("assays:Q", format=".2f"), alt.Tooltip("bal_acc:Q", format=".3f"),
           alt.Tooltip("ci_lo:Q", format=".3f", title="95% CI low"),
           alt.Tooltip("ci_hi:Q", format=".3f", title="95% CI high")]

    lines = alt.Chart(adaptive).mark_line(strokeWidth=2).encode(x=x, y=y, color=color,
                                                                 detail="policy:N")
    dots = alt.Chart(pd.concat([adaptive, fixed])).mark_circle(size=80, opacity=1).encode(
        x=x, y=y, color=color, tooltip=tip)
    ci = alt.Chart(fixed).mark_rule(color=SLATE, strokeWidth=2).encode(
        x=x, y=alt.Y("ci_lo:Q", scale=alt.Scale(zero=False)), y2="ci_hi:Q")
    st.altair_chart((ci + lines + dots).properties(height=360), width="stretch")
    st.caption(f"{n} TCGA tumors, including {n_pos} HER2-positive. Gray bars show 95% bootstrap "
               "intervals for the fixed strategies. Hover over a point for the strategy and score.")
    with st.expander("View the strategy scores"):
        st.dataframe(f.drop(columns=["subset", "label_set"]).round(3), hide_index=True)

    # Reliability: does a predicted 30% mean 30% of those tumors are clinically positive?
    calibration_path = paths.REPORTS_DIR / "her2_calibration.csv"
    if calibration_path.exists():
        st.subheader("Do the model’s probabilities match the results?")
        st.caption("TCGA held-out tumors. Each point groups tumors with similar predicted "
                   "probabilities and compares the estimate with the observed fraction.")
        cal = pd.read_csv(calibration_path)
        cal = cal[cal["label_set"] == label_set].assign(
            model=lambda d: d["model"].map(ASSAY_LABEL_BY_MODEL))
        model_order = list(ASSAY_LABEL_BY_MODEL.values())
        mcolor = alt.Color("model:N", title="Model", sort=model_order,
                           scale=alt.Scale(domain=model_order,
                                           range=[TEAL, BLUE, AMBER, PURPLE]))
        axis = alt.Scale(domain=[0, 1])
        diagonal = alt.Chart(pd.DataFrame({"v": [0, 1]})).mark_line(
            strokeDash=[4, 4], color=SLATE).encode(x=alt.X("v:Q", scale=axis),
                                                     y=alt.Y("v:Q", scale=axis))
        rel_line = alt.Chart(cal).mark_line(strokeWidth=2).encode(
            x=alt.X("predicted:Q", scale=axis, title="Average predicted probability",
                    axis=alt.Axis(format=".0%")),
            y=alt.Y("observed:Q", scale=axis, title="Observed HER2-positive share",
                    axis=alt.Axis(format=".0%")),
            color=mcolor)
        rel_dots = rel_line.mark_circle(size=70, opacity=1).encode(
            tooltip=["model:N", alt.Tooltip("predicted:Q", format=".2f"),
                     alt.Tooltip("observed:Q", format=".2f"), "n:Q"])
        st.altair_chart((diagonal + rel_line + rel_dots).properties(height=340),
                        width="stretch")
        st.caption("Points near the dashed line have close agreement. Hover for the number "
                   "of tumors behind each point.")
