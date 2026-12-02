"""External test on SYNTHETIC data only (never MET500): the whole `te origin external` path."""

import numpy as np
import pandas as pd
import pytest
import yaml

from tumor_evidence.origin import external
from tumor_evidence.origin.modeling import (
    CLASSES,
    dump_bytes,
    fit_modality,
    sha256_list,
)

GENES = [f"ENSG{i:011d}.1" for i in range(60)]
DRIVERS = ["TP53", "KRAS", "PIK3CA"]


def synthetic_cohort(n, cohort, seed, groups):
    rng = np.random.default_rng(seed)
    group = rng.choice(groups, n)
    ids = [f"{cohort}_{i}" for i in range(n)]
    x = rng.normal(0, 1, (n, len(GENES)))
    for k, c in enumerate(CLASSES):
        x[group == c, k * 6:(k + 1) * 6] += 3
    rna = pd.DataFrame(x.astype(np.float32), index=pd.Index(ids, name="sample_id"),
                       columns=GENES)
    dna = pd.DataFrame(rng.integers(0, 2, (n, len(DRIVERS))), index=rna.index,
                       columns=DRIVERS).astype(np.int8)
    dna["tmb_log10"] = rng.normal(1, 0.3, n).astype(np.float32)
    scope = ["in" if g in CLASSES else ("out" if g == "cholangio" else "other") for g in group]
    meta = pd.DataFrame({
        "cohort": cohort, "sample_id": ids, "patient_id": ids, "group": group,
        "label": [g if s == "in" else None for g, s in zip(group, scope, strict=True)],
        "scope": scope, "tcga_study": None, "oncotree": "X", "cancer_type_detailed": "x",
        "tcga_like_subtype": rng.random(n) > 0.2,
        "biopsy_site": rng.choice(["liver", "lymph_node", "soft_tissue", "bone_marrow", "lung"], n),
        "library": rng.choice(["polyA", "capture"], n), "run_id": ids,
        "libraries_available": "polyA", "has_rna": True, "dna_measured": True,
    })
    return meta, rna, dna


@pytest.fixture
def world(tmp_path, monkeypatch):
    data = tmp_path / "data"
    (data / "processed").mkdir(parents=True)
    monkeypatch.setenv("TE_DATA_DIR", str(data))
    tm, tr, td = synthetic_cohort(150, "tcga", 0, list(CLASSES))
    mm, mr, md = synthetic_cohort(120, "met500", 1, [*CLASSES, "cholangio", "other"])
    mm.loc[mm.index[:3], "dna_measured"] = False  # DNA not measured: no DNA row
    md = md.drop(index=mm["sample_id"].iloc[:3])
    pd.concat([tm, mm], ignore_index=True).to_parquet(data / "processed/origin_samples.parquet",
                                                      index=False)
    pd.concat([tr, mr]).to_parquet(data / "processed/origin_rna.parquet")
    pd.concat([td, md]).to_parquet(data / "processed/origin_dna.parquet")

    repo = tmp_path / "repo"
    (repo / "models").mkdir(parents=True)
    (repo / "configs").mkdir()
    (repo / "configs" / "drivers.txt").write_text("# test\n" + "\n".join(DRIVERS) + "\n")
    y = tm["label"].map({c: i for i, c in enumerate(CLASSES)}).to_numpy()
    dfeat = td[DRIVERS].astype(float).assign(tmb_z=(td["tmb_log10"] - td["tmb_log10"].mean())
                                             / td["tmb_log10"].std(ddof=0))
    bundles = {"rna": fit_modality("rna", tr, y, C=0.1, n_genes=30, rank=True),
               "rna_no_liver": fit_modality("rna_no_liver", tr[GENES[5:]], y, C=0.1, n_genes=30,
                                            rank=True),
               "dna": fit_modality("dna", dfeat, y, C=0.1, n_genes=None, rank=False)}
    cfg = {"code_commit": "c" * 40, "frozen_at": "test",
           "rna": {"input_genes_sha256": sha256_list(GENES)},
           "dna": {"features_sha256": sha256_list(bundles["dna"].features),
                   "driver_list": "configs/drivers.txt"},
           "model": {"models_dir": "models"},
           "deferral": {"thresholds": {"rna": 0.9, "dna": 0.5, "combined": 0.9}}}
    for m, b in bundles.items():
        (repo / "models" / f"{m}.joblib").write_bytes(dump_bytes(b))
        cfg["model"][m] = {"file": f"{m}.joblib"}
    (repo / "configs" / "frozen.yaml").write_text(yaml.safe_dump(cfg))
    return repo, data


def test_external_refuses_without_freeze(world, tmp_path):
    repo, _ = world
    with pytest.raises(SystemExit, match="REFUSED"):
        external.run(repo / "configs" / "frozen.yaml", repo, tmp_path / "out")
    assert not (tmp_path / "out").exists()


def test_external_end_to_end_on_synthetic_data(world, tmp_path, monkeypatch):
    repo, data = world
    monkeypatch.setattr(external, "require_frozen", lambda *a, **k: "f" * 40)
    monkeypatch.setattr(external, "load_frozen",
                        lambda p: yaml.safe_load((repo / "configs" / "frozen.yaml").read_text()))
    out = tmp_path / "out"
    external.run(repo / "configs" / "frozen.yaml", repo, out)
    text = (out / "origin_external.md").read_text()
    assert "f" * 40 in text and "c" * 40 in text
    for a in ("A1.", "A5.", "A7. FLAGSHIP", "A8.", "A9.", "A10."):
        assert a in text
    preds = pd.read_parquet(data / "processed" / external.PRED_FILE)
    assert len(preds) == 120
    no_dna = preds["sample_id"].isin([f"met500_{i}" for i in range(3)])
    assert preds.loc[no_dna, "conf_dna"].isna().all()
    assert np.allclose(preds.loc[no_dna, "conf_combined"], preds.loc[no_dna, "conf_rna"])
    ins = preds[preds["scope"] == "in"]
    assert (ins["pred_rna"] == ins["label"]).mean() > 0.8  # synthetic signal is easy
    assert ins["answered_met_rna"].mean() >= 0.8  # label-free 80% threshold (ties answer more)
    contrib = pd.read_parquet(data / "processed" / external.CONTRIB_FILE)
    assert set(contrib["model"]) == {"rna", "dna"}
    assert (out / "origin_external_liver.png").exists()
