# Functional spec (FSD)

> **Living document.** What the projects do, from the viewer's side. How they do it is in
> [TSD.md](TSD.md); plan and status are in [README.md](README.md). Last updated: **2026-12-02**.

## Who it's for

| Viewer | What they need to see in under 5 minutes |
|---|---|
| Interviewer (biotech / NVIDIA digital bio) | One real tumor where the next measurement changed the answer, then the result across all held-out tumors |
| Pathologist-minded reviewer | Labels are clinical (IHC/FISH), not research-derived; uncertainty is shown, not hidden |
| ML reviewer | Held-out evaluation, calibration, no tuning on the test set, n and CIs on every number |

## Project A: HER2, "Which test would you run next?"

### The question it answers

A tumor's research DNA result for *ERBB2* (the HER2 gene) is in hand. **Would seeing RNA or
protein next help more, and do we need either at all?** Score: agreement with the recorded
clinical HER2 result vs. the number of assays revealed.

### Viewer flow (Streamlit "HER2 replay" page)

```mermaid
flowchart TD
    A[Pick a tumor<br/>or 'show me a hard case'] --> B[DNA shown:<br/>ERBB2 copy number + GISTIC call<br/>model probability bar]
    B --> C{Viewer chooses}
    C -->|Reveal RNA| D[RNA value appears<br/>probability bar updates]
    C -->|Reveal protein| E[Protein value appears<br/>probability bar updates]
    C -->|Decide now| F
    D --> C
    E --> C
    F[Reveal clinical HER2 result<br/>+ which test decided it] --> G[Compare: what the adaptive policy<br/>would have revealed, and whether it matched]
```

1. **Pick a tumor.** Featured demo cases come first, then tumors sorted by how uncertain
   DNA leaves them. A separate "show me a hard case" button isn't built.
2. **DNA is shown first.** Raw value, position within the cohort, and the model's
   probability that the tumor is clinically HER2-positive.
3. **Reveal RNA or protein**, one at a time. The probability bar updates after each reveal.
4. **Decide.** The clinical HER2 result appears, along with which test decided it (IHC,
   FISH, or both).
5. **Compare** with what the adaptive policy would have revealed, and whether it got the
   right answer with fewer assays.

### Results view (same page, second tab)

- **Cost–agreement plot.** x-axis: mean assays revealed per tumor. y-axis: agreement with
  the clinical label (balanced accuracy). Five strategies:
  1. DNA only
  2. Always reveal RNA
  3. Always reveal protein
  4. Reveal everything
  5. Adaptive: reveal only when the DNA-only probability is uncertain, and pick whichever
     assay best resolves similar cases. Drawn as a curve across uncertainty thresholds.
- Error bars from bootstrap; **n** printed on the plot.
- Toggle: original / strict TCGA training labels; subset selector includes IHC-only,
  FISH-only and IHC+FISH-decided labels.
- Reliability plot: mean predicted vs. observed HER2+ rate per model.
- Toggle: TCGA (cross-validated) / CPTAC replay (external, mass-spec protein).

### Acceptance criteria

| # | Criterion | Status |
|---|---|---|
| A1 | One row per tumor with DNA, RNA, protein, clinical label, label source, for TCGA and CPTAC | ✅ |
| A2 | Audit lists usable counts and DNA/protein disagreement cases | ✅ |
| A3 | Models for all four observed sets are calibrated (reliability plot within CI of the diagonal) | ✅ ECE ≤ 0.04; reliability plot on the results tab |
| A4 | Cost–agreement plot with 5 strategies, bootstrap CIs, split by label source | ✅ label set + IHC / FISH / IHC+FISH subsets with n |
| A5 | Replay page works end to end through `brev port-forward` | ✅ both reveal orders + Start over tested (AppTest on Brev); viewed in a browser through the Brev port-forward 2026-12-02 |
| A6 | One named demo case where revealing an assay flipped the call to match the clinic | 🔄 no strict flip at 0.5 on CPTAC; X11BR019 (45% → 32%) and X09BR004 (assay choice matters) chosen |
| A7 | No hyperparameter or threshold chosen using CPTAC | ✅ band picked on TCGA only |

## Project B: Tissue of origin with deferral

### The question it answers

Given a **metastatic biopsy's** DNA and RNA, where did the cancer start? Return a **ranked
list** of likely origins, or **flag the case for review** when the evidence is weak or the
cancer type is outside what the model was trained on.

### Viewer flow (Streamlit "Case review" page)

```mermaid
flowchart TD
    A[Pick a metastatic sample] --> B[Shown: biopsy organ, library type]
    B --> C[Model output: ranked origins<br/>with calibrated probabilities]
    C --> D{Confident enough?}
    D -->|yes| E[Top-2 origins shown<br/>+ genes/mutations that drove the call]
    D -->|no| F[DEFER TO REVIEW flag<br/>+ why: low confidence or out of scope]
    E --> G[Reveal true origin]
    F --> G
```

1. **Pick a MET500 sample.** The biopsy organ (liver, lymph node, bone, …) and RNA library
   type are shown.
2. **Ranked origins** with calibrated probabilities, from DNA-only, RNA-only and combined
   models side by side.
3. **Decision.** Either the top-2 origins plus the genes and mutations that drove the call,
   or a **defer** flag saying why: confidence is too low, or the sample looks like nothing
   seen in training.
4. **Reveal the true origin.**

### Results view

- Top-1 / top-2 accuracy for DNA-only, RNA-only and combined: TCGA hold-out next to MET500.
- **Risk–coverage curve.** Error vs. % of cases deferred.
- Accuracy **by biopsy organ** (only where n allows).
- **Out-of-scope test:** % of excluded cancer types flagged, at the threshold that keeps ~80% of in-scope cases.
- **Liver-gene ablation:** liver-metastasis accuracy before and after removing genes
  expressed in normal liver.

### Interview demo script

1. Open **two liver biopsies with different known primaries**.
2. For each, show the RNA-only and combined predictions and whether the **frozen policy**
   would answer or defer.
3. Reveal the recorded origins.
4. Finish with the result across **every** eligible liver biopsy, with patient counts and
   uncertainty, so a hospital reviewer gets a recognizable case and an ML reviewer can judge
   whether the example generalizes. (Use another biopsy organ if liver numbers are too small.)

### Acceptance criteria

| # | Criterion | Status |
|---|---|---|
| B1 | Audit table: MET500 samples by cancer type × biopsy organ × library × modality | ✅ `reports/origin_audit.md` |
| B2 | Class list (4–6 types) and out-of-scope set chosen from the audit | ✅ approved 2026-12-02: 5 in scope, 3 out of scope |
| B3 | `configs/frozen.yaml` committed **before** any MET500 prediction | ✅ freeze commit `f70165f` (2026-12-02); guard also covers code and model hashes |
| B4 | All five results above produced, with n and CIs | ✅ `reports/origin_external.md` (A1–A10), reproduced from a fresh clone |
| B5 | Case-review page works end to end through `brev port-forward` | 🔄 `app/pages/2_Origin_case_review.py` script-tested (featured liver pair MO_1355 / MO_1416, confident miss MO_1536) and viewed in a browser through the Brev port-forward on 2026-12-02 (looked right; fixed hidden bar labels) |
| B6 | Limitations stated: known-origin metastases ≠ cancer of unknown primary | ✅ limitations section of the external report |

## Out of scope

- Clinical claims of any kind. This is a research benchmark.
- Raw-read reprocessing (Parabricks). TCGA and MET500 raw reads are controlled-access.
- Cancer of unknown primary validation (needs a dedicated cohort).
- Multi-user deployment; the app is a single-user demo over an SSH tunnel.
