"""Storage-independent ProteoBench calculation compatibility."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
import pytest
from apb2.api import ParsedLevels, packaged_rule_declarations
from scipy import sparse

from apb_proteobench.calculation.contracts import QuantitativeLevelInput
from apb_proteobench.calculation.intermediate import align_runs, compute_intermediate
from apb_proteobench.calculation.mapping import render_proteobench_features
from apb_proteobench.calculation.metrics import ScoreConfig, build_scores, compute_roc_auc
from apb_proteobench.configuration.load import load_module
from apb_proteobench.integration import extract_layer
from apb_proteobench.workflow import (
    MixedSpeciesDiagnostics,
    ProteoBenchCompatibleScoring,
    analyze_level,
)
from conftest import matrix_values, module_settings, parsed_result, quantitative_input

GOLDEN = Path(__file__).parent / "data" / "small_legacy_intermediate.txt"


def test_hye_intermediate_matches_legacy_golden() -> None:
    inputs = quantitative_input()
    result = MixedSpeciesDiagnostics().diagnose(inputs, module_settings())

    pd.testing.assert_frame_equal(
        result.legacy,
        pd.read_csv(GOLDEN, index_col=0),
        check_dtype=False,
    )
    assert result.varm["included"].tolist() == [True, True, True, False, False, False]


def test_a_vendor_decoy_is_excluded_like_a_contaminant() -> None:
    inputs = dataclasses.replace(
        quantitative_input(), decoys=np.array([True, False, False, False, False, False])
    )

    result = MixedSpeciesDiagnostics().diagnose(inputs, module_settings())

    assert result.varm["included"].tolist() == [False, True, True, False, False, False]


def _vendor_shaped(rule: str, protein_column: str) -> ParsedLevels:
    """The shared result bound to another vendor's rule, its protein list in that vendor's column.

    The level carries no column roles: scoring finds every column through apb-catalog.
    """
    parsed = parsed_result(rule_json=packaged_rule_declarations()[(rule, "peptidoform_ion")][0])
    level = parsed.levels["peptidoform_ion"]
    level.var.frame = level.var.frame.rename({"Protein_Ids": protein_column})
    return parsed


def test_a_vendor_that_marks_no_decoys_has_none_in_either_variant() -> None:
    # PEAKS marks no decoys, so neither set has a decoy row for it; a stray mark is not read.
    parsed = _vendor_shaped("peaks/rules.json", "Accession")
    level = parsed.levels["peptidoform_ion"]
    level.var.frame = level.var.frame.with_columns(
        pl.Series("apb_Decoy", [True, False, False, False, False, False])
    )

    for proteins in ("matched", "vendor"):
        calculation = extract_layer(parsed, module_settings(), "Intensity", proteins).calculation
        assert not calculation.decoys.any()


def test_vendor_proteins_add_the_vendor_contaminant_mark_matched_proteins_do_not() -> None:
    # FragPipe marks decoys and contaminants itself; only the vendor variant reads its mark.
    parsed = _vendor_shaped("fragpipe/rules.json", "Protein")
    level = parsed.levels["peptidoform_ion"]
    level.var.frame = level.var.frame.with_columns(
        pl.Series("apb_Decoy", [True, False, False, False, False, False]),
        pl.Series("apb_Contaminant", [False, True, False, False, False, False]),
    )

    matched = extract_layer(parsed, module_settings(), "Intensity", "matched").calculation
    vendor = extract_layer(parsed, module_settings(), "Intensity", "vendor").calculation

    assert matched.contaminants.tolist() == [False, False, False, True, False, False]
    assert vendor.contaminants.tolist() == [False, True, False, True, False, False]
    assert matched.decoys.tolist() == vendor.decoys.tolist() == [True] + [False] * 5


def test_vendor_proteins_decide_species_and_contaminants_from_the_reported_members() -> None:
    # The peptide of feature 5 occurs in a human and a yeast protein; the vendor reports one.
    parsed = parsed_result()
    level = parsed.levels["peptidoform_ion"]
    level.varm["fasta_validation"] = level.varm["fasta_validation"].with_columns(
        pl.Series("reported_member_organisms", ["HUMAN", "YEAST", "ECOLI", "", "HUMAN", ""]),
        pl.Series("reported_members_contaminant", [False, False, True, False, False, False]),
    )

    matched = extract_layer(parsed, module_settings(), "Intensity", "matched").calculation
    vendor = extract_layer(parsed, module_settings(), "Intensity", "vendor").calculation

    assert matched.matched_organisms.tolist()[4] == "HUMAN;YEAST"
    assert vendor.matched_organisms.tolist()[4] == "HUMAN"
    assert matched.contaminants.tolist() == [False, False, False, True, False, False]
    assert vendor.contaminants.tolist() == [False, False, True, False, False, False]


def test_each_variant_reads_its_own_proteins_without_a_protein_assignment_role() -> None:
    # i2MassChroQ lists matched proteins and infers no group: no protein_assignment role.
    parsed = _vendor_shaped("i2masschroq/rules.json", "proteins")
    level = parsed.levels["peptidoform_ion"]
    level.varm["fasta_validation"] = level.varm["fasta_validation"].with_columns(
        pl.Series("fasta_matching_protein_ids", [f"sp|F{index}|X" for index in range(6)])
    )

    matched = extract_layer(parsed, module_settings(), "Intensity", "matched")
    vendor = extract_layer(parsed, module_settings(), "Intensity", "vendor")

    assert matched.calculation.reported_proteins.tolist()[0] == "sp|F0|X"
    assert vendor.calculation.reported_proteins.tolist()[0] == "P1_HUMAN"
    assert matched.roles.proteins == "fasta_validation/fasta_matching_protein_ids"
    assert vendor.roles.proteins == "proteins"


def test_scoring_names_apb_fasta_when_peptide_verification_has_not_run() -> None:
    parsed = dataclasses.replace(parsed_result(), metadata={})

    with pytest.raises(LookupError, match="apb-fasta verify-peptides"):
        extract_layer(parsed, module_settings(), "Intensity", "matched")


def test_hy_uses_the_same_configuration_driven_calculation() -> None:
    result = analyze_level(
        quantitative_input(hy=True),
        module_settings(hy=True),
        MixedSpeciesDiagnostics(),
        ProteoBenchCompatibleScoring(),
    )

    assert set(result.diagnostics.legacy["species"]) == {"HUMAN", "YEAST"}
    assert result.scores.nr_feature == 3


def test_scoring_does_not_render_the_intermediate_as_text(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def refuse_text_rendering(_frame: pd.DataFrame, /, **_kwargs: object) -> str:
        raise AssertionError("scoring rendered the intermediate as text")

    monkeypatch.setattr(pd.DataFrame, "to_string", refuse_text_rendering)
    result = analyze_level(
        quantitative_input(),
        module_settings(),
        MixedSpeciesDiagnostics(),
        ProteoBenchCompatibleScoring(),
    )
    assert result.scores.nr_feature == 3
    assert "intermediate_hash" not in result.scores.model_dump()


def test_single_cell_hy_module_matches_hand_computed_ratios() -> None:
    configuration = load_module(Path(__file__).parent / "data" / "dia_singlecell.toml").settings
    samples = configuration.samples
    inputs = QuantitativeLevelInput(
        observations=pd.DataFrame(
            {
                "sample_name": [sample.sample_name for sample in samples],
                "condition": [sample.condition for sample in samples],
            }
        ),
        matrix=np.asarray([[12.0, 2.0]] * 3 + [[10.0, 10.0]] * 3),
        feature_ids=pd.Index(["H/2", "Y/2"]),
        reported_proteins=pd.Series(["P1_HUMAN", "P2_YEAST"]),
        matched_organisms=pd.Series(["HUMAN", "YEAST"]),
        contaminants=np.array([False, False]),
        decoys=np.array([False, False]),
        level="peptidoform_ion",
    )

    result = analyze_level(
        inputs,
        configuration,
        MixedSpeciesDiagnostics(),
        ProteoBenchCompatibleScoring(),
    )

    assert set(result.diagnostics.legacy["species"]) == {"HUMAN", "YEAST"}
    assert result.diagnostics.legacy["epsilon"].abs().max() == pytest.approx(0.0, abs=2e-7)
    assert result.scores.nr_feature == 2
    assert result.scores.results["1"].root["roc_auc"] == 1.0


def test_dense_and_sparse_diagnostics_are_equal() -> None:
    inputs = quantitative_input()
    configuration = module_settings()
    design = align_runs(inputs.observations, configuration)
    dense = compute_intermediate(
        inputs.matrix,
        inputs.feature_ids,
        inputs.matched_organisms,
        inputs.contaminants,
        inputs.decoys,
        configuration,
        design,
        "peptidoform_ion",
    )
    sparse_result = compute_intermediate(
        sparse.csr_matrix(np.nan_to_num(matrix_values(), nan=0.0)),
        inputs.feature_ids,
        inputs.matched_organisms,
        inputs.contaminants,
        inputs.decoys,
        configuration,
        design,
        "peptidoform_ion",
    )
    pd.testing.assert_frame_equal(dense.varm, sparse_result.varm)
    pd.testing.assert_frame_equal(dense.legacy, sparse_result.legacy)


def test_score_names_cutoffs_and_roc_edge_cases() -> None:
    result = MixedSpeciesDiagnostics().diagnose(quantitative_input(), module_settings())
    scores = build_scores(result.legacy, ScoreConfig(species=("HUMAN", "YEAST", "ECOLI")))
    tied = pd.DataFrame(
        {
            "species": ["HUMAN", "HUMAN", "YEAST", "YEAST"],
            "log2_A_vs_B": [0.0, 1.0, 0.0, 1.0],
            "log2_expectedRatio": [0.0, 0.0, 1.0, 1.0],
        }
    )

    assert list(scores.results) == ["1", "2", "3", "4", "5", "6"]
    assert scores.results["1"].root["nr_feature"] == 3
    assert scores.results["1"].root["roc_auc"] == 1.0
    assert np.isnan(scores.results["5"].root["CV_median"])
    assert compute_roc_auc(tied) == 0.5
    assert np.isnan(compute_roc_auc(tied[tied["species"] == "HUMAN"]))


def test_feature_rendering_uses_apb_canonical_unimod_vocabulary() -> None:
    features = pd.Series(["AC[UNIMOD:4]DM[UNIMOD:35]/2", "PEPTIDEC-[UNIMOD:4]/2"])

    assert render_proteobench_features(features).tolist() == [
        "AC[Carbamidomethyl]DM[Oxidation]/2",
        "PEPTIDEC-[Carbamidomethyl]/2",
    ]
    assert render_proteobench_features(
        features, drop_final_residue_modifications=True
    ).tolist() == ["AC[Carbamidomethyl]DM/2", "PEPTIDEC/2"]


def test_alignment_rejects_conflicting_design() -> None:
    inputs = quantitative_input()
    inputs.observations.loc[0, "condition"] = "B"

    with pytest.raises(ValueError, match="does not match module condition"):
        MixedSpeciesDiagnostics().diagnose(inputs, module_settings())


def _changed_species_frame(log2_expected_ratio: list[float]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "species": ["HUMAN", "HUMAN", "HUMAN", "YEAST", "YEAST", "ECOLI"],
            "nr_observed": [6, 6, 2, 6, 3, 6],
            "epsilon": [0.1, -0.3, 0.5, 0.2, -0.6, 1.0],
            "Intensity_mean_A": [10.0, 1e3, 1e5, 1.0, 10.0, 1.0],
            "Intensity_mean_B": [1e2, 1e3, np.nan, 1.0, 1.0, 1.0],
            "log2_A_vs_B": [0.0] * 6,
            "log2_expectedRatio": log2_expected_ratio,
            "CV_A": [0.1] * 6,
            "CV_B": [0.1] * 6,
        }
    )


def test_changed_species_and_dynamic_range_match_hand_computed_values() -> None:
    intermediate = _changed_species_frame([0.0, 0.0, 0.0, -1.0, -1.0, 1.0])
    config = ScoreConfig(species=("HUMAN", "YEAST", "ECOLI"), default_cutoff=1, max_nr_observed=7)
    scores = build_scores(intermediate, config)
    all_rows, observed_six, empty = (scores.results[cutoff].root for cutoff in ("1", "6", "7"))

    assert all_rows == pytest.approx(
        all_rows
        | {
            "median_abs_epsilon_changed_global": 0.6,
            "mean_abs_epsilon_changed_global": 0.6,
            "median_abs_epsilon_changed_eq_species": 0.7,
            "median_abs_epsilon_HUMAN": 0.3,
            "nr_quantified_changed": 3,
            "nr_quantified_HUMAN": 3,
            "nr_quantified_ECOLI": 1,
            "dynamic_range_HUMAN_A": 3.2,
            "dynamic_range_HUMAN_B": 0.8,
            "dynamic_range_HUMAN": 2.0,
            "dynamic_range_YEAST_A": 0.8,
            "dynamic_range_YEAST_B": 0.0,
            "dynamic_range_ECOLI_A": 0.0,
        }
    )
    assert not [name for name in all_rows if "plasma" in name or "spike_ins" in name]
    assert observed_six["dynamic_range_HUMAN_A"] == pytest.approx(1.6)
    assert observed_six["mean_abs_epsilon_HUMAN"] == pytest.approx(0.2)
    assert observed_six["nr_quantified_YEAST"] == 1
    assert empty["dynamic_range_HUMAN"] == empty["nr_quantified_HUMAN"] == 0
    assert scores.dynamic_range_HUMAN == pytest.approx(2.0)
    assert scores.median_abs_epsilon_HUMAN == pytest.approx(0.3)
    assert scores.median_abs_epsilon_changed_global == pytest.approx(0.6)
    assert scores.nr_quantified_changed == 3


def test_changed_species_exclude_only_the_species_closest_to_one_to_one() -> None:
    # HUMAN at 1.2 changes least, so as for roc_auc it is the unchanged species.
    intermediate = _changed_species_frame([0.26, 0.26, 0.26, -2.3, -2.3, 2.0])
    scores = build_scores(intermediate, ScoreConfig(species=("HUMAN", "YEAST", "ECOLI")))

    assert scores.results["1"].root["nr_quantified_changed"] == 3
    assert scores.results["1"].root["median_abs_epsilon_changed_global"] == pytest.approx(0.6)


def test_missing_human_scores_nan_at_the_default_cutoff() -> None:
    intermediate = _changed_species_frame([0.0, 0.0, 0.0, -1.0, -1.0, 1.0])
    scores = build_scores(intermediate, ScoreConfig(species=("YEAST", "ECOLI"), default_cutoff=3))
    without_human = build_scores(
        intermediate[intermediate["species"] != "HUMAN"],
        ScoreConfig(species=("HUMAN", "YEAST", "ECOLI"), default_cutoff=3),
    )

    assert np.isnan(scores.dynamic_range_HUMAN)
    assert np.isnan(without_human.median_abs_epsilon_HUMAN)
    assert np.isnan(without_human.dynamic_range_HUMAN)
