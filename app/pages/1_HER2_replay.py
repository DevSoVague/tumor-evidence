"""HER2 replay: DNA first, then reveal RNA or protein, then the clinical answer.

Reads data/processed/her2_oof.parquet and reports/her2_frontier.csv, both written by
`te her2 benchmark`. Probabilities come from models trained on TCGA (out-of-fold for TCGA
tumors, refit on all TCGA for the CPTAC replay), so no shown tumor was seen in training.
"""

import altair as alt
import pandas as pd
import streamlit as st

from tumor_evidence import paths
from tumor_evidence.her2.benchmark import pick_band

st.set_page_config(page_title="HER2 replay", layout="wide")

# Reference palette, categorical slots 1-3, plus a neutral for fixed strategies.
BLUE, ORANGE, AQUA, YELLOW, NEUTRAL = "#257de0", "#f47230", "#00b894", "#f2a600", "#8a8a8a"
ASSAY_LABEL_BY_MODEL = {"D": "DNA", "DR": "DNA + RNA", "DP": "DNA + protein",
                        "DRP": "DNA + RNA + protein"}
FEATURED = {
    "X11BR019": "DNA amplified, model unsure; protein settles it (clinic: negative).",
    "X09BR004": "Strongly amplified; RNA would mislead, protein confirms (clinic: positive).",
    "X09BR007": "Clinic positive, but every assay looks low: an honest miss.",
}
ASSAY_LABEL = {"": "DNA", "R": "DNA + RNA", "P": "DNA + protein", "RP": "DNA + RNA + protein"}
PROB_COLUMN = {"": "p_D", "R": "p_DR", "P": "p_DP", "RP": "p_DRP"}


@st.cache_data
def load(oof_path: str, frontier_path: str, mtime: float):
    return pd.read_parquet(oof_path), pd.read_csv(frontier_path)


oof_path = paths.processed_dir() / "her2_oof.parquet"
frontier_path = paths.REPORTS_DIR / "her2_frontier.csv"
if not (oof_path.exists() and frontier_path.exists()):
    st.info("No benchmark yet. On this machine run `uv run te her2 benchmark`, then reload.")
    st.stop()
oof, frontier = load(str(oof_path), str(frontier_path), oof_path.stat().st_mtime)

st.title("Which test would you run next?")
st.caption(
    "Each tumor starts with its DNA result for ERBB2 (HER2). Reveal RNA or protein and watch "
    "the model's probability that the clinic called it HER2-positive."
)

with st.expander("How to read this page", expanded=False):
    st.markdown(
        """
**The idea.** A pathology team has one test result in hand (DNA) and can order more (RNA,
protein). Here you play that team on a real tumor: reveal tests one at a time and watch how
sure the model gets, then compare with what the clinic recorded.

**The three numbers (z within cohort).** Each is how far this tumor sits from the *typical*
tumor in the same study, in robust standard deviations. **0 = typical, +2 = clearly higher,
−2 = clearly lower.** Tumors with a true HER2 amplification usually sit far above 0 on all
three; some clinically positive tumors do not, which is why the clinical label is not a
perfect answer key. The GISTIC2 line is the lab's discrete DNA call: 2 means high-level
amplification.

**The bars.** Each bar is the model's probability that the clinic called this tumor
HER2-positive, using only what you have revealed so far. The top bar is DNA alone. Each new
bar adds the test you just revealed, in the order you clicked. A bar that *moves* is a test
that changed the model's mind; a bar that barely moves is a test that added nothing.

**The dashed line (0.5).** Right of it, the model would call the tumor positive; left of it,
negative. That call is what "Your current call" compares with the clinic.

**The blue box.** The adaptive policy: if DNA leaves the probability within a small band of
0.5, it says which test to reveal next (the band was chosen on TCGA, never on CPTAC);
otherwise it says to stop and decide.

**The clinic's answer.** Hidden until you turn it on, so you can commit to a call first. It
also says which clinical test decided it (IHC, FISH, both, or the study's clinical record).

**Worked example (strict labels, CPTAC): X09BR007.** DNA is amplified (z +1.84) but only
modestly, so the model starts at 21%. RNA and protein are both low, so the probability falls to
17%. The model calls it negative; the clinic said positive. That is an honest miss, not a bug.

**Sidebar.** *Training labels:* "strict" trains on TCGA tumors whose clinical records agree
with each other; "original" uses every tumor with a definite label. *Tumors:* "CPTAC" is a
different study the models never saw; "TCGA (held-out folds)" scores each tumor with a model
that was not trained on it. No tumor shown here was in its own model's training data.
        """
    )

with st.sidebar:
    label_set = st.radio(
        "Training labels",
        ["strict", "original"],
        help="strict = TCGA tumors whose clinical IHC/FISH fields agree with each other.",
    )
    split = st.radio(
        "Tumors",
        ["cptac_replay", "tcga_cv"],
        format_func={"cptac_replay": "CPTAC (external replay)",
                     "tcga_cv": "TCGA (held-out folds)"}.get,
    )

all_usable = frontier[(frontier["label_set"] == label_set)
                      & (frontier["subset"] == "all usable tumors")]
band = pick_band(all_usable)
tumors = oof[(oof["split"] == split) & (oof["label_set"] == label_set)].reset_index(drop=True)

replay_tab, results_tab = st.tabs(["Replay a tumor", "Results across tumors"])

# ------------------------------------------------------------------ replay
with replay_tab:
    tumors["uncertainty"] = 0.5 - (tumors["p_D"] - 0.5).abs()
    featured = [t for t in FEATURED if t in set(tumors["patient_id"])]
    ordered = featured + [
        t for t in tumors.sort_values("uncertainty", ascending=False)["patient_id"]
        if t not in featured
    ]
    pick = st.selectbox(
        "Tumor (featured cases first, then most DNA-uncertain)",
        ordered,
        format_func=lambda t: f"{t}  ★" if t in FEATURED else t,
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
    c1, c2, c3, c4 = st.columns(4)
    c1.button("Reveal RNA", disabled="R" in revealed, on_click=reveal, args=("R",))
    c2.button("Reveal protein", disabled="P" in revealed, on_click=reveal, args=("P",))
    show_answer = c3.toggle("Show clinical answer", key=answer_key)
    c4.button("Start over", on_click=start_over)

    measures = [("DNA", "z_dna", True), ("RNA", "z_rna", "R" in revealed),
                ("protein", "z_protein", "P" in revealed)]
    cols = st.columns(3)
    for col, (name, field, shown) in zip(cols, measures, strict=True):
        col.metric(f"ERBB2 {name} (z within cohort)", f"{row[field]:+.2f}" if shown else "hidden")
    st.caption(f"GISTIC2 DNA call: {int(row['dna_call'])} (2 = high-level amplification). "
               "z: 0 = a typical tumor in this cohort, positive = higher than typical.")

    # Probability path: one bar per stage revealed so far, in reveal order.
    stages = [""] + ([revealed[0]] if revealed else []) + (["RP"] if len(revealed) == 2 else [])
    current = stages[-1]  # "", "R", "P" or "RP": the model for everything seen so far
    path = pd.DataFrame({
        "stage": [ASSAY_LABEL[s] for s in stages],
        "order": range(len(stages)),
        "p": [float(row[PROB_COLUMN[s]]) for s in stages],
    })
    bars = alt.Chart(path).mark_bar(color=BLUE, cornerRadiusEnd=4, height=18).encode(
        x=alt.X("p:Q", scale=alt.Scale(domain=[0, 1]), title="P(clinically HER2-positive)"),
        y=alt.Y("stage:N", sort=alt.SortField("order"), title=None,
                axis=alt.Axis(labelLimit=220, labelOverlap=False)),
        tooltip=[alt.Tooltip("stage:N", title="Seen"), alt.Tooltip("p:Q", format=".2f")],
    )
    labels = bars.mark_text(align="left", dx=6, color="currentColor").encode(
        text=alt.Text("p:Q", format=".2f")
    )
    threshold = alt.Chart(pd.DataFrame({"x": [0.5]})).mark_rule(
        strokeDash=[4, 4], color=NEUTRAL
    ).encode(x="x:Q")
    st.altair_chart((bars + labels + threshold).properties(height=40 + 36 * len(stages)),
                    width="stretch")

    st.caption("Each bar adds one more thing you have seen (top = DNA only). Longer bar = the "
               "model thinks the clinic more likely called it HER2-positive. Dashed line = 0.5, "
               "the point where the model's call flips.")

    p_d = float(row["p_D"])
    if abs(p_d - 0.5) < band:
        first = "RNA" if row["choice"] == "R" else "protein"
        advice = f"DNA leaves it uncertain (within ±{band:.2f} of 0.5): reveal **{first}** next."
    else:
        advice = f"DNA is decisive (outside ±{band:.2f} of 0.5): decide without another assay."
    st.info(f"Adaptive policy (band chosen on TCGA): {advice}")

    if show_answer:
        call = "positive" if float(row[PROB_COLUMN[current]]) >= 0.5 else "negative"
        truth = row["her2_status"]
        decided = row.get("her2_decided_by") or "clinical record"
        message = (f"Clinic: **{truth}** (decided by {decided}). "
                   f"Your current call: **{call}**.")
        (st.success if call == truth else st.warning)(message)

# ------------------------------------------------------------------ results
with results_tab:
    subsets = sorted(frontier.loc[frontier["label_set"] == label_set, "subset"].unique(),
                     key=lambda s: s != "all usable tumors")
    subset = st.selectbox("TCGA tumors scored", subsets)
    f = frontier[(frontier["label_set"] == label_set) & (frontier["subset"] == subset)].copy()
    n, n_pos = int(f["n"].iloc[0]), int(f["n_pos"].iloc[0])
    st.markdown(
        "**How to read this chart.** Each point is a strategy for deciding which test to run. "
        "**Left to right** is how many extra tests you pay for (0 = DNA only, 2 = RNA and "
        "protein). **Higher** is better agreement with the clinical result (balanced accuracy: "
        "the average of correctly calling the positives and correctly calling the negatives). "
        "Grey dots with bars are fixed strategies and their 95% intervals; coloured lines are "
        "the adaptive policies as the \"uncertain\" band widens. A strategy up and to the left "
        "of another gets better agreement with fewer tests. If two points' bars overlap, the "
        "data cannot tell them apart."
    )

    adaptive = f[f["band"].notna()].copy()
    adaptive["policy"] = adaptive["strategy"].str.replace("adaptive: ", "", regex=False)
    fixed = f[f["band"].isna()].copy()
    fixed["policy"] = "fixed strategy"

    domain = ["choose", "RNA first", "protein first", "fixed strategy"]
    color = alt.Color("policy:N", scale=alt.Scale(domain=domain,
                      range=[BLUE, ORANGE, AQUA, NEUTRAL]), title="Policy")
    x = alt.X("assays:Q", title="Mean assays revealed after DNA", scale=alt.Scale(domain=[0, 2]))
    y = alt.Y("bal_acc:Q", title="Balanced accuracy vs. clinical label",
              scale=alt.Scale(zero=False))
    tip = [alt.Tooltip("strategy:N"), alt.Tooltip("band:Q", format=".2f"),
           alt.Tooltip("assays:Q", format=".2f"), alt.Tooltip("bal_acc:Q", format=".3f"),
           alt.Tooltip("ci_lo:Q", format=".3f", title="95% CI low"),
           alt.Tooltip("ci_hi:Q", format=".3f", title="95% CI high")]

    lines = alt.Chart(adaptive).mark_line(strokeWidth=2).encode(x=x, y=y, color=color,
                                                                 detail="policy:N")
    dots = alt.Chart(pd.concat([adaptive, fixed])).mark_circle(size=80, opacity=1).encode(
        x=x, y=y, color=color, tooltip=tip)
    ci = alt.Chart(fixed).mark_rule(color=NEUTRAL, strokeWidth=2).encode(
        x="assays:Q", y="ci_lo:Q", y2="ci_hi:Q")
    names = alt.Chart(fixed).mark_text(align="left", dx=8, dy=-8, color="currentColor").encode(
        x="assays:Q", y="bal_acc:Q", text="strategy:N")
    st.altair_chart((ci + lines + dots + names).properties(height=380),
                    width="stretch")
    st.caption(f"n = {n} tumors ({n_pos} HER2-positive). Grey bars: 95% bootstrap CI for the "
               "fixed strategies. Lines: adaptive policies across uncertainty bands.")
    with st.expander("Table"):
        st.dataframe(f.drop(columns=["subset", "label_set"]).round(3), hide_index=True)

    # Reliability: does a predicted 30% mean 30% of those tumors are clinically positive?
    calibration_path = paths.REPORTS_DIR / "her2_calibration.csv"
    if calibration_path.exists():
        st.subheader("Calibration (TCGA, out-of-fold)")
        cal = pd.read_csv(calibration_path)
        cal = cal[cal["label_set"] == label_set].assign(
            model=lambda d: d["model"].map(ASSAY_LABEL_BY_MODEL))
        model_order = list(ASSAY_LABEL_BY_MODEL.values())
        mcolor = alt.Color("model:N", title="Model", sort=model_order,
                           scale=alt.Scale(domain=model_order,
                                           range=[BLUE, ORANGE, AQUA, YELLOW]))
        axis = alt.Scale(domain=[0, 1])
        diagonal = alt.Chart(pd.DataFrame({"v": [0, 1]})).mark_line(
            strokeDash=[4, 4], color=NEUTRAL).encode(x=alt.X("v:Q", scale=axis),
                                                     y=alt.Y("v:Q", scale=axis))
        rel_line = alt.Chart(cal).mark_line(strokeWidth=2).encode(
            x=alt.X("predicted:Q", scale=axis, title="Mean predicted P(HER2+)"),
            y=alt.Y("observed:Q", scale=axis, title="Observed fraction HER2+"),
            color=mcolor)
        rel_dots = rel_line.mark_circle(size=70, opacity=1).encode(
            tooltip=["model:N", alt.Tooltip("predicted:Q", format=".2f"),
                     alt.Tooltip("observed:Q", format=".2f"), "n:Q"])
        st.altair_chart((diagonal + rel_line + rel_dots).properties(height=340),
                        width="stretch")
        st.caption("Dashed line = perfect calibration. Bins with few tumors are noisy; "
                   "hover a point for its n.")
