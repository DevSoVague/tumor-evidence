"""Clinical HER2 reference labels.

The label is what the pathology lab reported (IHC and/or FISH), never anything computed
from the research assays. We also record which clinical test decided each label, because
FISH is itself a DNA measurement: a FISH-decided label will agree with research DNA copy
number partly by construction. Report results split by `decided_by` for that reason.

TCGA rules (close to ASCO/CAP practice; IHC 3+ or FISH-amplified counts as positive):
    FISH positive                       -> positive  (decided by FISH, or IHC+FISH)
    IHC positive                        -> positive  (IHC; flagged if FISH was negative)
    FISH negative                       -> negative  (FISH, or IHC+FISH)
    IHC negative                        -> negative  (IHC)
    IHC or FISH equivocal, unresolved   -> equivocal
    nothing usable                      -> unknown
"""

from __future__ import annotations

import math
from dataclasses import dataclass

POSITIVE = "positive"
NEGATIVE = "negative"
EQUIVOCAL = "equivocal"
UNKNOWN = "unknown"


@dataclass(frozen=True)
class Her2Label:
    status: str
    decided_by: str | None = None
    ihc_fish_discordant: bool = False


def _norm(value: object) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    text = str(value).strip().lower()
    return text or None


def tcga_label(ihc: object, fish: object) -> Her2Label:
    ihc, fish = _norm(ihc), _norm(fish)
    discordant = {ihc, fish} == {POSITIVE, NEGATIVE}
    if fish == POSITIVE:
        return Her2Label(POSITIVE, "IHC+FISH" if ihc == POSITIVE else "FISH", discordant)
    if ihc == POSITIVE:
        return Her2Label(POSITIVE, "IHC", discordant)
    if fish == NEGATIVE:
        return Her2Label(NEGATIVE, "IHC+FISH" if ihc == NEGATIVE else "FISH", discordant)
    if ihc == NEGATIVE:
        return Her2Label(NEGATIVE, "IHC")
    if ihc == EQUIVOCAL or fish == EQUIVOCAL:
        return Her2Label(EQUIVOCAL, "IHC" if ihc == EQUIVOCAL else "FISH")
    return Her2Label(UNKNOWN)


def tcga_strict_label(ihc: object, ihc_score: object, fish: object, fish_ratio: object) -> str:
    """High-confidence TCGA label, from clinical fields only (never the research assays).

    Positive needs quantitative support (IHC score 3, or FISH positive with ratio >= 2 when a
    ratio is recorded); negative needs IHC score 0/1 or FISH negative (ratio < 2 when recorded).
    Any internal contradiction, or no quantitative support, gives 'unknown':
        - IHC status disagrees with IHC score (e.g. 'positive' with score 1)
        - FISH status disagrees with FISH ratio
        - positive and negative evidence together (e.g. IHC 3+ and FISH negative)
    """
    ihc, fish = _norm(ihc), _norm(fish)
    score = _num(ihc_score)
    ratio = _num(fish_ratio)

    if score is not None and (ihc == POSITIVE and score < 3 or ihc == NEGATIVE and score >= 2):
        return UNKNOWN
    if ratio is not None and (fish == POSITIVE and ratio < 2 or fish == NEGATIVE and ratio >= 2):
        return UNKNOWN

    pos = score == 3 or (fish == POSITIVE and ratio is not None and ratio >= 2)
    neg = (score is not None and score <= 1) or (fish == NEGATIVE and ratio is not None and ratio < 2)
    # Opposing evidence of any kind (quantitative or just a recorded status) disqualifies.
    if pos and (neg or ihc == NEGATIVE or fish == NEGATIVE):
        return UNKNOWN
    if neg and (ihc == POSITIVE or fish == POSITIVE):
        return UNKNOWN
    return POSITIVE if pos else NEGATIVE if neg else UNKNOWN


def _num(value: object) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def cptac_label(status: object) -> Her2Label:
    """CPTAC 2020 gives one 'updated clinical' call per tumor, without the method used."""
    status = _norm(status)
    if status in (POSITIVE, NEGATIVE, EQUIVOCAL):
        return Her2Label(status, "clinical record")
    return Her2Label(UNKNOWN)
