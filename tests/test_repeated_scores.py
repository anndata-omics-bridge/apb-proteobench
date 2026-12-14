"""Regression for score drift when retrying the same submission."""

import pandas as pd

from apb_proteobench.calculation.metrics import ScoreConfig, build_scores


def test_equal_species_means_use_a_stable_reduction_order() -> None:
    frame = pd.DataFrame(
        {
            "species": ["YEAST", "HUMAN", "ECOLI"],
            "epsilon": [1.0, 1e-16, 1e-16],
            "nr_observed": [6, 6, 6],
            "CV_A": [0.1, 0.2, 0.3],
            "CV_B": [0.1, 0.2, 0.3],
            "Intensity_mean_A": [1.0, 1.0, 1.0],
            "Intensity_mean_B": [1.0, 1.0, 1.0],
            "log2_expectedRatio": [1.0, 0.0, 2.0],
            "log2_A_vs_B": [0.0, 1.0, 2.0],
        }
    )
    config = ScoreConfig(species=("HUMAN", "YEAST", "ECOLI"))
    expected = build_scores(frame, config)
    assert expected.mean_abs_epsilon_eq_species == (1e-16 + 1e-16 + 1.0) / 3
    repeated = build_scores(frame.iloc[::-1], config)
    assert expected.mean_abs_epsilon_eq_species == repeated.mean_abs_epsilon_eq_species
    assert list(expected.results["1"].root) == list(repeated.results["1"].root)
