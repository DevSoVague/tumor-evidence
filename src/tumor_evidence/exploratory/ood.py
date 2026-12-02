"""EXPLORATORY: can distance from the training data flag cancers the model never saw?

The frozen experiment (f70165f) found that confidence alone cannot tell an untrained cancer
type from a trained one. This asks whether a distance-based score does better. It was designed
AFTER seeing the MET500 results, so it is exploratory, never a pre-registered result.

Settings, fixed in the code before the first run and never tuned on MET500:
  * Space: the frozen RNA model's own inputs (floor-filtered genes -> per-sample ranks ->
    its 5,000 top-variance genes -> its scaler), then PCA to N_PCS components fit on TCGA.
  * Score "distance": Mahalanobis distance to the nearest class centre, with one pooled
    within-class covariance (Ledoit-Wolf). Higher = further from anything trained.
  * Baseline "confidence": 1 - the frozen model's top-class probability.
  * TCGA operating point: the cutoff that lets 95% of held-out TCGA samples pass, from
    5-fold patient-level cross-validation (detector and classifier refit in every fold).
  * MET500 labels are used only to score the result: in-scope vs not, never to fit or choose.

Run: uv run python -m tumor_evidence.exploratory.ood      (on the Brev box; needs the features)
Writes reports/origin_exploratory_ood.{md,png} and origin_exploratory_ood_scores.csv.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import UTC, datetime

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score, roc_curve

from tumor_evidence import paths
from tumor_evidence.origin import modeling
from tumor_evidence.origin.evaluate import OriginModel, bootstrap_ci, patient_folds

N_PCS = 50
PASS_TCGA = 0.95
FPR_POINT = 0.20
N_FOLDS = 5
N_BOOT = 1000
SEED = 0
GROUPS = ("cholangio", "bladder", "melanoma", "other")
# "other" is MET500's unclassified-diagnosis group, not the whole scope=="other" set.
GROUP_NAMES = {"other": "'other' diagnosis group"}
MODELS_DIR = paths.REPO_ROOT / "models" / "origin"
FROZEN_FREEZE_COMMIT = "f70165f64374f695c89ab41091d148668c8737ae"


@dataclass
class Detector:
    pca: PCA
    means: np.ndarray  # classes x components
    precision: np.ndarray  # components x components

    @classmethod
    def fit(cls, z: np.ndarray, y: np.ndarray, n_pcs: int = N_PCS) -> Detector:
        pca = PCA(n_components=n_pcs, random_state=SEED).fit(z)
        p = pca.transform(z)
        classes = np.unique(y)
        means = np.vstack([p[y == c].mean(axis=0) for c in classes])
        resid = p - means[np.searchsorted(classes, y)]
        return cls(pca, means, LedoitWolf().fit(resid).precision_)

    def distance(self, z: np.ndarray) -> np.ndarray:
        """Mahalanobis distance from each row to its nearest class centre."""
        p = self.pca.transform(z)
        d2 = np.stack([np.einsum("ij,jk,ik->i", p - m, self.precision, p - m)
                       for m in self.means], axis=1)
        return np.sqrt(np.clip(d2.min(axis=1), 0, None))


def read_note(name: str) -> str:
    """Hand-written interpretation kept in reports/notes/, so regenerated reports include it."""
    path = paths.REPORTS_DIR / "notes" / name
    return path.read_text().strip() if path.exists() else "(not written yet)"


def embed(model: OriginModel, x: np.ndarray) -> np.ndarray:
    """The classifier's own view of a sample: ranks -> chosen genes -> standardised."""
    return model.scaler_.transform(model._prep(x)[:, model.genes_])


def auroc_ci(is_out: np.ndarray, score: np.ndarray, n_boot: int = N_BOOT):
    """AUROC of `score` for telling out (1) from in (0), with a bootstrap 95% CI."""
    return bootstrap_ci(roc_auc_score, is_out.astype(int), score, n_boot=n_boot, seed=SEED)


def tpr_at_fpr(is_out: np.ndarray, score: np.ndarray, fpr_max: float = FPR_POINT) -> float:
    fpr, tpr, _ = roc_curve(is_out.astype(int), score)
    return float(tpr[fpr <= fpr_max].max())


def tcga_cutoffs(x: np.ndarray, y: np.ndarray, groups: np.ndarray) -> dict[str, float]:
    """Cutoffs letting PASS_TCGA of held-out TCGA samples pass, from patient-level CV."""
    conf, dist = np.full(len(y), np.nan), np.full(len(y), np.nan)
    for train, test in patient_folds(y, groups, n_splits=N_FOLDS, seed=SEED):
        model = OriginModel(n_genes=5000, rank=True, C=0.01, seed=SEED).fit(x[train], y[train])
        conf[test] = model.predict_proba(x[test]).max(axis=1)
        det = Detector.fit(embed(model, x[train]), y[train])
        dist[test] = det.distance(embed(model, x[test]))
    return {"confidence": float(np.quantile(1 - conf, PASS_TCGA)),
            "distance": float(np.quantile(dist, PASS_TCGA)),
            "tcga_conf_median": float(np.median(conf)), "tcga_dist_median": float(np.median(dist))}


def flagged_rate(flags: np.ndarray) -> tuple[float, float, float]:
    return bootstrap_ci(lambda a: float(np.mean(a)), flags.astype(float), n_boot=N_BOOT,
                        seed=SEED)


def run() -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    genes = modeling.read_gene_list(MODELS_DIR / "rna_input_genes.txt")
    meta, rna, _ = modeling.load_tables(columns=genes)
    bundle = modeling.load_model(MODELS_DIR / "rna.joblib")
    if list(bundle.features) != genes:
        raise SystemExit("frozen RNA model inputs differ from models/origin/rna_input_genes.txt")

    tcga = meta[(meta["cohort"] == "tcga") & meta["has_rna"]].sort_values("sample_id")
    met = meta[(meta["cohort"] == "met500") & meta["has_rna"]].sort_values("sample_id")
    x_t = rna.loc[tcga["sample_id"], genes].to_numpy(float)
    y_t = modeling.label_index(tcga["label"])
    x_m_df = rna.loc[met["sample_id"], genes]

    # Frozen model + a detector fit on all TCGA in the frozen model's own space.
    conf = bundle.predict_proba(x_m_df).max(axis=1)
    pred_path = paths.processed_dir() / "origin_met500_predictions.parquet"
    if pred_path.exists():
        frozen = pd.read_parquet(pred_path).set_index("sample_id")["conf_rna"]
        if not np.allclose(frozen.reindex(met["sample_id"]).to_numpy(), conf, atol=1e-9):
            raise SystemExit("confidences differ from the frozen run's predictions")
    det = Detector.fit(embed(bundle.model, x_t), y_t)
    dist = det.distance(embed(bundle.model, x_m_df.to_numpy(float)))

    cuts = tcga_cutoffs(x_t, y_t, tcga["sample_id"].to_numpy())
    scores = pd.DataFrame({"sample_id": met["sample_id"].to_numpy(),
                           "scope": met["scope"].to_numpy(), "group": met["group"].to_numpy(),
                           "biopsy_site": met["biopsy_site"].to_numpy(),
                           "confidence_score": 1 - conf, "distance_score": dist})
    scores["flag_confidence"] = scores["confidence_score"] > cuts["confidence"]
    scores["flag_distance"] = scores["distance_score"] > cuts["distance"]
    scores.to_csv(paths.REPORTS_DIR / "origin_exploratory_ood_scores.csv", index=False)

    inn = scores[scores["scope"] == "in"]
    comparisons = {"out of scope (bile duct, bladder, melanoma)": scores["scope"] == "out",
                   "all not-trained (out of scope + other)": scores["scope"] != "in",
                   **{GROUP_NAMES.get(g, g): scores["group"] == g for g in GROUPS}}
    rows = []
    for name, mask in comparisons.items():
        sub = pd.concat([inn, scores[mask & (scores["scope"] != "in")]])
        is_out = (sub["scope"] != "in").to_numpy()
        row = {"not-trained group": name, "n in scope": int((~is_out).sum()),
               "n not trained": int(is_out.sum())}
        for key, col in (("confidence", "confidence_score"), ("distance", "distance_score")):
            est, lo, hi = auroc_ci(is_out, sub[col].to_numpy())
            row[f"AUROC {key}"] = f"{est:.3f} ({lo:.3f}-{hi:.3f})"
            row[f"flagged at 20% false alarms, {key}"] = (
                f"{tpr_at_fpr(is_out, sub[col].to_numpy()):.0%}")
        rows.append(row)
    auroc_table = pd.DataFrame(rows)

    op_rows = []
    for label, mask in (("in scope (false alarms)", scores["scope"] == "in"),
                        ("out of scope", scores["scope"] == "out"),
                        ("other cancers", scores["scope"] == "other")):
        sub = scores[mask]
        row = {"cases": label, "n": len(sub)}
        for key, col in (("confidence", "flag_confidence"), ("distance", "flag_distance")):
            est, lo, hi = flagged_rate(sub[col].to_numpy())
            row[f"flagged, {key}"] = f"{est:.1%} ({lo:.1%}-{hi:.1%})"
        op_rows.append(row)
    op_table = pd.DataFrame(op_rows)

    _figure(scores, plt)
    text = _report(auroc_table, op_table, cuts, len(tcga), len(met))
    (paths.REPORTS_DIR / "origin_exploratory_ood.md").write_text(text)
    print(text)


def _figure(scores: pd.DataFrame, plt) -> None:
    palette = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    inn = scores[scores["scope"] == "in"]
    out = scores[scores["scope"] == "out"]
    sub = pd.concat([inn, out])
    is_out = (sub["scope"] == "out").to_numpy()
    for color, (name, col) in zip(palette, (("Confidence", "confidence_score"),
                                            ("Distance", "distance_score")), strict=False):
        fpr, tpr, _ = roc_curve(is_out.astype(int), sub[col].to_numpy())
        a1.plot(fpr, tpr, color=color, lw=2, label=name)
    a1.plot([0, 1], [0, 1], color="#8a8a8a", lw=1, ls="--")
    a1.set(xlabel="In-scope cases wrongly flagged", ylabel="Out-of-scope cases flagged",
           title=f"Out of scope vs in scope (n={len(out)} vs {len(inn)})")
    a1.legend(frameon=False)
    order = ["in", "cholangio", "bladder", "melanoma", "other"]
    labels = {"in": "In scope"}
    data = [inn["distance_score"]] + [scores[scores["group"] == g]["distance_score"]
                                      for g in order[1:]]
    a2.boxplot(data, vert=False, showfliers=False, tick_labels=[
        f"{labels.get(g, g)} (n={len(d)})" for g, d in zip(order, data, strict=True)])
    a2.set(xlabel="Distance from the nearest trained class (higher = less familiar)",
           title="Distance score by group")
    fig.savefig(paths.REPORTS_DIR / "origin_exploratory_ood.png", dpi=150)
    plt.close(fig)


def _md(df: pd.DataFrame) -> str:
    head = "| " + " | ".join(df.columns) + " |\n|" + "|".join("---" for _ in df.columns) + "|\n"
    return head + "\n".join("| " + " | ".join(str(v) for v in r) + " |"
                            for r in df.itertuples(index=False))


def _report(auroc: pd.DataFrame, ops: pd.DataFrame, cuts: dict, n_tcga: int, n_met: int) -> str:
    stamp = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    return f"""# EXPLORATORY: flagging untrained cancer types by distance

**Status: exploratory.** Designed after the frozen MET500 results (freeze `{FROZEN_FREEZE_COMMIT[:7]}`).
It changes nothing in the frozen experiment, lives outside the frozen paths, and was not
pre-registered. Generated {stamp} by `python -m tumor_evidence.exploratory.ood`.

## Question

The frozen test showed the model confidently answers many cancers it was never trained on
(for example 75% of bile-duct cases). Does a distance-based score separate trained from
untrained cancers better than the model's confidence?

## Method (fixed before the first run)

- Space: the frozen RNA model's inputs, PCA to {N_PCS} components fit on {n_tcga} TCGA primaries.
- **Distance** = Mahalanobis distance to the nearest of the five class centres (pooled
  covariance, Ledoit-Wolf). **Confidence** = 1 − the frozen model's top-class probability.
- Evaluation: {n_met} MET500 patients with RNA. Labels are used only to score (trained
  vs not), never to fit or choose anything.
- TCGA cutoffs let {PASS_TCGA:.0%} of held-out TCGA samples pass (5-fold patient-level CV, detector
  and classifier refit in every fold): distance {cuts["distance"]:.2f}, confidence score
  {cuts["confidence"]:.4f}.

## Can the score separate untrained from trained cancers? (AUROC; 0.5 = chance, 1 = perfect)

{_md(auroc)}

## At the TCGA-chosen cutoff

A case is **flagged** when its score is above the cutoff chosen on TCGA.

{_md(ops)}

![ood](origin_exploratory_ood.png)

## How to read this

- **AUROC** is the chance that a randomly chosen untrained case scores as less familiar than a
  randomly chosen trained one. Compare the two columns: a higher distance AUROC means distance
  is the better detector.
- **Flagged at 20% false alarms** is the share of untrained cases caught if you accept wrongly
  flagging 20% of trained ones.
- **TCGA-chosen cutoff**: in-scope MET500 cases are metastases, which differ from the primary
  tumors the cutoff was set on, so a good share of them is flagged too. That is the cost of
  using a cutoff learned on primaries.

## Limitations

- Exploratory and post hoc: the method was chosen after seeing MET500 results (although its
  settings were fixed before this run and nothing was tuned on MET500).
- "Not trained" groups are small (bile duct 24, bladder 16, melanoma 13) and heterogeneous.
  "Other" is a mix of many cancer types, some of which are close to trained types.
- A cancer that looks like a trained type (bile duct resembles esophagus/stomach) is hard for
  any distance score, however good.
- Biopsy organ and library are not controlled for here.
"""


if __name__ == "__main__":
    run()
