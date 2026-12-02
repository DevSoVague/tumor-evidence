"""Readers for cBioPortal datahub files.

Two formats matter here:

* Clinical tables: a few '#'-prefixed metadata lines, then a tab-separated header row and
  one row per patient or sample. Missing values are spelled many ways ("NA",
  "[Not Available]", ...) and all become NaN.
* Molecular matrices: one row per gene (or per "GENE|antibody" / "GENE|protein-id"), one
  column per sample. Every file orders its sample columns differently, so always join on
  sample ID, never on position.

`read_matrix_rows` streams the file and keeps only the rows you ask for, so pulling ERBB2
out of a 190 MB expression matrix takes about a second and almost no memory.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

NA_TOKENS = frozenset(
    {
        "",
        "NA",
        "NaN",
        "nan",
        "[Not Available]",
        "[Not Evaluated]",
        "[Not Applicable]",
        "[Unknown]",
        "[Discrepancy]",
    }
)
ID_COLUMNS = frozenset({"Hugo_Symbol", "Entrez_Gene_Id", "Composite.Element.REF"})


def read_clinical(path: str | Path) -> pd.DataFrame:
    """Read a data_clinical_*.txt file as strings, with every NA spelling turned into NaN."""
    path = Path(path)
    with path.open() as fh:
        n_meta = 0
        for line in fh:
            if not line.startswith("#"):
                break
            n_meta += 1
    df = pd.read_csv(path, sep="\t", skiprows=n_meta, dtype=str, keep_default_na=False)
    return df.where(~df.isin(NA_TOKENS))


def read_matrix_rows(
    path: str | Path, keys: Iterable[str], *, match: str = "symbol"
) -> pd.DataFrame:
    """Return a samples x keys float table for the requested matrix rows.

    match="symbol": a row matches key K when its row ID, cut at the first '|', equals K
                    ("ERBB2|NP_004439.2" matches "ERBB2").
    match="exact":  the row ID must equal K exactly (use for RPPA: "ERBB2|HER2" and not
                    the phospho antibody "ERBB2|HER2_pY1248").

    Raises KeyError if a key matches no row, ValueError if it matches more than one.
    """
    if match not in ("symbol", "exact"):
        raise ValueError(f"match must be 'symbol' or 'exact', got {match!r}")
    wanted = list(dict.fromkeys(keys))
    wanted_set = set(wanted)
    found: dict[str, list[float]] = {}

    with Path(path).open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        n_id = 0
        while n_id < len(header) and header[n_id] in ID_COLUMNS:
            n_id += 1
        if n_id == 0:
            raise ValueError(f"{path}: first column is {header[0]!r}, not a gene ID column")
        samples = header[n_id:]

        for line_no, line in enumerate(fh, start=2):
            row_id = line.partition("\t")[0]
            key = row_id if match == "exact" else row_id.split("|", 1)[0]
            if key not in wanted_set:
                continue
            if key in found:
                raise ValueError(f"{path}: {key!r} matches more than one row (line {line_no})")
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(
                    f"{path}: line {line_no} has {len(fields)} fields, header has {len(header)}"
                )
            found[key] = [_to_float(v) for v in fields[n_id:]]

    missing = [k for k in wanted if k not in found]
    if missing:
        raise KeyError(f"{path}: no row for {missing}")
    out = pd.DataFrame({k: found[k] for k in wanted}, index=pd.Index(samples, name="sample_id"))
    if out.index.duplicated().any():
        raise ValueError(f"{path}: duplicate sample columns")
    return out


def _to_float(value: str) -> float:
    value = value.strip()
    if value in NA_TOKENS:
        return math.nan
    return float(value)
