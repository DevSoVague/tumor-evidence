"""Matplotlib figures for the tissue-of-origin reports (TCGA CV and MET500 external)."""

from __future__ import annotations

from pathlib import Path

import numpy as np

COLORS = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
GRAY = "#8a8a8a"


def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _style(ax) -> None:
    ax.grid(color="#eeeeee", linewidth=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def reliability(curves: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], out: Path,
                title: str, min_n: int = 10) -> None:
    """curves: name -> (mean confidence per bin, accuracy per bin, n per bin). Bins with fewer
    than `min_n` cases are not drawn (their n still counts in the legend)."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    ax.plot([0, 1], [0, 1], color=GRAY, linestyle="--", linewidth=1, label="perfect calibration")
    for (name, (conf, acc, n)), c in zip(curves.items(), COLORS, strict=False):
        ok = n >= min_n
        ax.plot(conf[ok], acc[ok], marker="o", color=c, label=f"{name} (n={int(n.sum())})")
    title = f"{title}\n(bins with < {min_n} cases not drawn)"
    ax.set_xlabel("mean top-class probability (bin)")
    ax.set_ylabel("observed accuracy (bin)")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def risk_coverage(curves: dict[str, tuple[np.ndarray, np.ndarray]], out: Path, title: str,
                  marks: dict[str, tuple[float, float]] | None = None,
                  target: float | None = 0.8) -> None:
    """curves: name -> (coverage, error among answered). marks: name -> (coverage, error)."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    for (name, (cov, risk)), c in zip(curves.items(), COLORS, strict=False):
        ax.plot(cov, risk, color=c, linewidth=1.6, label=f"{name} (n={len(cov)})")
        if marks and name in marks:
            mc, mr = marks[name]
            ax.plot([mc], [mr], marker="o", color=c, markeredgecolor="black", markersize=7)
    if target:
        ax.axvline(target, color=GRAY, linestyle="--", linewidth=1,
                   label=f"target coverage {target:.0%}")
    ax.set_xlabel("coverage (share of cases answered, most confident first)")
    ax.set_ylabel("error among answered cases")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(bottom=0)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def grouped_bars(groups: list[str], series: dict[str, list[tuple[float, float, float]]],
                 ns: dict[str, list[int]], out: Path, title: str, ylabel: str = "top-1 accuracy",
                 reference: float | None = None, reference_label: str = "") -> None:
    """Bars with 95% CI whiskers. series: name -> [(est, lo, hi)] per group; ns: same shape."""
    plt = _plt()
    k = len(series)
    width = 0.8 / max(k, 1)
    x = np.arange(len(groups))
    fig, ax = plt.subplots(figsize=(max(6.0, 1.25 * len(groups) * max(k, 1) * 0.6 + 2), 4.6))
    for j, ((name, vals), c) in enumerate(zip(series.items(), COLORS, strict=False)):
        est = np.array([v[0] for v in vals], float)
        lo = np.array([v[1] for v in vals], float)
        hi = np.array([v[2] for v in vals], float)
        pos = x - 0.4 + width * (j + 0.5)
        ax.bar(pos, np.nan_to_num(est), width * 0.92, color=c, label=name)
        err = np.vstack([np.nan_to_num(est - lo), np.nan_to_num(hi - est)])
        ax.errorbar(pos, np.nan_to_num(est), yerr=err, fmt="none", ecolor="black",
                    elinewidth=0.8, capsize=2)
        for p, h, n in zip(pos, hi, ns[name], strict=True):
            ax.text(p, (0 if np.isnan(h) else h) + 0.015, f"n={n}", ha="center", va="bottom",
                    fontsize=6.5, rotation=90)
    if reference is not None:
        ax.axhline(reference, color=GRAY, linestyle="--", linewidth=1, label=reference_label)
    ax.set_xticks(x)
    ax.set_xticklabels(groups, fontsize=8)
    ax.set_ylim(0, 1.25)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=8, ncol=min(4, k + (reference is not None)),
              loc="upper center", bbox_to_anchor=(0.5, -0.1))
    _style(ax)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)


def confusion(matrix: np.ndarray, rows: list[str], cols: list[str], out: Path, title: str) -> None:
    """Counts heatmap (rows = true, cols = predicted), shaded by row share."""
    plt = _plt()
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("blue", ["#ffffff", COLORS[0]])
    share = matrix / np.maximum(matrix.sum(axis=1, keepdims=True), 1)
    fig, ax = plt.subplots(figsize=(1.0 * len(cols) + 2.6, 0.62 * len(rows) + 1.8))
    ax.imshow(share, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            ax.text(j, i, int(matrix[i, j]), ha="center", va="center", fontsize=8,
                    color="white" if share[i, j] > 0.6 else "black")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=30, ha="right", fontsize=8)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r} (n={int(matrix[i].sum())})" for i, r in enumerate(rows)], fontsize=8)
    ax.set_xlabel("predicted")
    ax.set_ylabel("true")
    ax.set_title(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
