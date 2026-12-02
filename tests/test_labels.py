import math

import pytest

from tumor_evidence.her2.labels import cptac_label, tcga_label, tcga_strict_label

NAN = math.nan


@pytest.mark.parametrize(
    ("ihc", "fish", "status", "decided_by", "discordant"),
    [
        ("Positive", NAN, "positive", "IHC", False),
        ("Positive", "Positive", "positive", "IHC+FISH", False),
        ("Positive", "Negative", "positive", "IHC", True),  # IHC 3+ stands
        ("Negative", "Positive", "positive", "FISH", True),  # amplification wins
        ("Equivocal", "Positive", "positive", "FISH", False),
        ("Equivocal", "Negative", "negative", "FISH", False),
        ("Negative", "Negative", "negative", "IHC+FISH", False),
        ("Negative", NAN, "negative", "IHC", False),
        ("Equivocal", NAN, "equivocal", "IHC", False),
        ("Equivocal", "Equivocal", "equivocal", "IHC", False),
        (NAN, "Equivocal", "equivocal", "FISH", False),
        ("Indeterminate", "Negative", "negative", "FISH", False),
        ("Indeterminate", NAN, "unknown", None, False),
        (NAN, NAN, "unknown", None, False),
    ],
)
def test_tcga_label(ihc, fish, status, decided_by, discordant):
    label = tcga_label(ihc, fish)
    assert (label.status, label.decided_by, label.ihc_fish_discordant) == (
        status,
        decided_by,
        discordant,
    )


@pytest.mark.parametrize(
    ("raw", "status"),
    [("Positive", "positive"), ("negative", "negative"), ("equivocal", "equivocal"),
     ("NA", "unknown"), (NAN, "unknown")],
)
def test_cptac_label(raw, status):
    assert cptac_label(raw).status == status


@pytest.mark.parametrize(
    ("ihc", "score", "fish", "ratio", "status"),
    [
        ("Positive", 3, NAN, NAN, "positive"),
        ("Positive", 1, NAN, NAN, "unknown"),  # status contradicts score
        ("Positive", NAN, NAN, NAN, "unknown"),  # no quantitative support
        ("Equivocal", 2, "Positive", 2.5, "positive"),
        ("Equivocal", 2, "Positive", 1.4, "unknown"),  # FISH status contradicts ratio
        ("Equivocal", 2, NAN, NAN, "unknown"),
        ("Negative", 1, NAN, NAN, "negative"),
        ("Negative", 0, "Negative", 1.1, "negative"),
        ("Negative", 1, "Positive", 3.0, "unknown"),  # IHC 1+ vs FISH amplified
        ("Positive", 3, "Negative", 1.2, "unknown"),  # IHC 3+ vs FISH negative
        (NAN, NAN, "Negative", 1.0, "negative"),
        (NAN, NAN, "Negative", NAN, "unknown"),
    ],
)
def test_tcga_strict_label(ihc, score, fish, ratio, status):
    assert tcga_strict_label(ihc, score, fish, ratio) == status
