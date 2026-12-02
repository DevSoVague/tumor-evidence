import numpy as np
import pandas as pd

from tumor_evidence.her2.benchmark import apply_policy, balanced_accuracy

# Four tumors: confident negative, uncertain, uncertain, confident positive (by DNA).
O = pd.DataFrame(
    {
        "p_D": [0.05, 0.45, 0.55, 0.95],
        "p_DR": [0.05, 0.48, 0.90, 0.95],
        "p_DP": [0.05, 0.10, 0.52, 0.95],
        "p_DRP": [0.05, 0.08, 0.92, 0.95],
        "choice": ["R", "P", "R", "P"],
    }
)


def test_fixed_strategies_cost():
    assert apply_policy(O, "DNA only")[1].sum() == 0
    assert apply_policy(O, "everything")[1].tolist() == [2, 2, 2, 2]


def test_adaptive_reveals_only_inside_band_and_second_if_still_uncertain():
    p, cost = apply_policy(O, "RNA first", band=0.1)
    # tumor 1: RNA 0.48 still uncertain -> second reveal (DRP 0.08)
    # tumor 2: RNA 0.90 resolves -> one reveal
    assert cost.tolist() == [0, 2, 1, 0]
    assert np.allclose(p, [0.05, 0.08, 0.90, 0.95])


def test_choose_uses_per_tumor_choice():
    p, cost = apply_policy(O, "choose", band=0.1)
    # tumor 1 chooses protein (0.10 resolves); tumor 2 chooses RNA (0.90 resolves)
    assert cost.tolist() == [0, 1, 1, 0]
    assert np.allclose(p, [0.05, 0.10, 0.90, 0.95])


def test_balanced_accuracy():
    y = np.array([1, 1, 0, 0])
    assert balanced_accuracy(y, np.array([1, 0, 0, 0])) == 0.75
