"""Entrapment scoring from vendor files through APB2, apb-catalog and the CLI."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl
import pytest
from apb2.api import ParseRuleCompiler, read_parsed_levels
from apb_fasta.api import FastaAnnotator

from apb_proteobench.api import EntrapmentAnalyzer
from apb_proteobench.cli.app import app
from apb_proteobench.configuration.entrapment import load_packaged_entrapment_module
from apb_proteobench.entrapment import CATALOGUE, DIAGNOSTICS_SLOT

COLUMNS = (
    "Run",
    "Modified.Sequence",
    "Stripped.Sequence",
    "Precursor.Charge",
    "Precursor.Id",
    "Protein.Group",
    "Protein.Ids",
    "Protein.Names",
    "Genes",
    "Precursor.Normalised",
    "Q.Value",
    "Lib.Q.Value",
    "Global.Q.Value",
)
# Run, modified sequence, run q-value, library q-value, global q-value. Pair 0: the
# entrapment loses on every kind; pair 1: tied on run and library, better on global;
# pair 2: worse on run, better on library and global. GGMC's and HHHC's carbamidomethyl sits
# on their last residue.
ROWS = (
    ("R1", "AAAK", 0.001, 0.001, 0.001),
    ("R2", "AAAK", 0.003, 0.001, 0.001),
    ("R1", "CCCK", 0.002, 0.002, 0.002),
    ("R1", "DDDK", 0.003, 0.003, 0.003),
    ("R1", "EEEK", 0.003, 0.003, 0.0005),
    ("R1", "GGMC(UniMod:4)", 0.004, 0.004, 0.004),
    ("R1", "HHHC(UniMod:4)", 0.005, 0.0005, 0.0005),
)
# ProteoBench's entrapment FASTA: each target directly before its entrapment.
PEPTIDES = ("AAAK", "CCCK", "DDDK", "EEEK", "GGMC", "HHHC")

FRAGPIPE_25 = """\
# FragPipe version 25.0
# FragDIA version 0.13.0
msfragger.precursor_mass_lower=-10
msfragger.precursor_mass_upper=10
msfragger.precursor_mass_units=1
msfragger.fragment_mass_tolerance=20
msfragger.fragment_mass_units=1
msfragger.allowed_missed_cleavage_1=1
msfragger.search_enzyme_name_1=nocleavage
msfragger.search_enzyme_name_2=null
msfragger.num_enzyme_termini=2
msfragger.table.fix-mods=57.02146,C (cysteine),true,-1
msfragger.table.var-mods=15.9949,M,true,1
msfragger.max_variable_mods_per_peptide=3
msfragger.digest_min_length=7
msfragger.digest_max_length=35
"""


def _write_inputs(folder: Path) -> tuple[Path, Path, Path]:
    lines = ["\t".join(COLUMNS)]
    for run, modified, q_value, library, experiment in ROWS:
        stripped = modified.split("(", 1)[0]
        lines.append(
            "\t".join(
                (
                    run,
                    modified,
                    stripped,
                    "2",
                    f"{modified}2",
                    "P1",
                    "P1",
                    "P1_HUMAN",
                    "GENE1",
                    "1000",
                    str(q_value),
                    str(library),
                    str(experiment),
                )
            )
        )
    data = folder / "report.tsv"
    data.write_text("\n".join(lines) + "\n", encoding="utf-8")
    parameters = folder / "report.log.txt"
    parameters.write_text(
        "DIA-NN 1.8.1 (Data-Independent Acquisition by Neural Networks)\ndiann --unimod4\n",
        encoding="utf-8",
    )
    fasta = folder / "peptides.fasta"
    fasta.write_text(
        "".join(
            f">sp|{p}_{kind}|{p}_{kind}\n{p}\n"
            for p, kind in zip(PEPTIDES, ("target", "p_target") * 3, strict=True)
        ),
        encoding="utf-8",
    )
    return data, parameters, fasta


def _fasta(fasta: Path) -> FastaAnnotator:
    return FastaAnnotator.read((fasta,))


def test_every_catalogued_q_value_is_scored_by_key_and_location(tmp_path: Path) -> None:
    data, parameters, fasta = _write_inputs(tmp_path)
    parsed = (
        ParseRuleCompiler.detect(data, parameters, requested_levels=("peptidoform_ion",))
        .compile()
        .parse()
    )
    analyzer = EntrapmentAnalyzer(
        load_packaged_entrapment_module("entrapment_dia_astral"), _fasta(fasta)
    )

    result = analyzer.analyze(parsed)

    assert {name: scores.paired_FDP for name, scores in result.scores.items()} == {
        "layers.q_value": 3 / 6,
        "var.library_q_value": 5 / 6,
        "var.q_value": 7 / 6,
    }
    assert result.precursors.get_column("charge").to_list() == [2] * 6
    run = result.scores["layers.q_value"]
    assert (run.nr_id_features, run.lower_bound_FDP, run.combined_FDP) == (6, 0.5, 1.0)
    assert run.reported_fdr_parsed_from_input == pytest.approx(0.005)
    sequences = dict(result.precursors.select("peptide", "sequence").iter_rows())
    assert sequences["GGMC"] == "GGMC[Carbamidomethyl]", "last-residue modification"
    best = dict(result.precursors.select("peptide", "layers.q_value").iter_rows())
    assert best["AAAK"] == pytest.approx(0.001), "best run"

    ion = result.parsed.levels["peptidoform_ion"]
    labels = ion.varm[DIAGNOSTICS_SLOT]
    assert isinstance(labels, pl.DataFrame)
    assert labels.height == ion.var.frame.height
    assert sorted(labels.get_column("label").to_list()) == ["entrapment"] * 3 + ["target"] * 3
    stored = ion.metadata["proteobench"]
    assert isinstance(stored, dict)
    record = stored["result"]
    assert isinstance(record, dict)
    entrapment = record["entrapment"]
    assert isinstance(entrapment, dict)
    assert sorted(entrapment) == ["layers.q_value", "var.library_q_value", "var.q_value"]
    assert stored["details"] == [{"slot": "varm", "name": DIAGNOSTICS_SLOT}]
    summary = stored["summary"]
    assert isinstance(summary, list)
    assert {(entry["name"], entry["layer"]) for entry in summary if isinstance(entry, dict)} == {
        (name, q_value)
        for name in ("identified_features", "combined_fdp", "paired_fdp")
        for q_value in ("layers.q_value", "var.library_q_value", "var.q_value")
    }
    catalog = result.parsed.metadata["catalog"]
    assert isinstance(catalog, dict)
    assert CATALOGUE in catalog


def test_decoys_are_left_out_before_scoring(tmp_path: Path) -> None:
    data, parameters, fasta = _write_inputs(tmp_path)
    header, *rows = data.read_text(encoding="utf-8").splitlines()
    decoy = rows[0].replace("AAAK", "KAAA")  # a peptide the entrapment FASTA does not hold
    data.write_text(
        "\n".join((f"{header}\tDecoy", *(f"{row}\t0" for row in rows), f"{decoy}\t1")) + "\n",
        encoding="utf-8",
    )
    parsed = (
        ParseRuleCompiler.detect(data, parameters, requested_levels=("peptidoform_ion",))
        .compile()
        .parse()
    )
    assert parsed.levels["peptidoform_ion"].var.frame.get_column("apb_Decoy").sum() == 1
    analyzer = EntrapmentAnalyzer(
        load_packaged_entrapment_module("entrapment_dia_astral"), _fasta(fasta)
    )

    result = analyzer.analyze(parsed)

    assert "KAAA" not in result.precursors.get_column("peptide")
    run = result.scores["layers.q_value"]
    assert (run.nr_id_features, run.paired_FDP) == (6, 3 / 6)
    labels = result.parsed.levels["peptidoform_ion"].varm[DIAGNOSTICS_SLOT]
    assert isinstance(labels, pl.DataFrame)
    assert labels.get_column("label").null_count() == 1, "the decoy stays in the result, unlabelled"


def test_fragdia_is_ranked_by_its_global_precursor_q_value(tmp_path: Path) -> None:
    _, _, fasta = _write_inputs(tmp_path)
    q_values = {"AAAK": 0.001, "CCCK": 0.002, "DDDK": 0.004, "EEEK": 0.003}
    peptides = list(q_values)
    # FragDIA's columns; the empty ones carry nothing entrapment scoring reads.
    empty = (
        *("Prev AA", "Next AA", "Start", "End", "Peptide Length", "M/Z", "Assigned Modifications"),
        *("Mapped Proteins", "Protein ID", "Entry Name", "Gene", "Protein Description"),
        "Mapped Genes",
    )
    measured = ("Apex Retention Time", "Retention Time Start", "Retention Time End")
    data = tmp_path / "combined_precursor.tsv"
    pl.DataFrame(
        {
            "Peptide Sequence": peptides,
            "Modified Sequence": peptides,
            "Charge": [2] * 4,
            "Protein": [f"sp|{peptide}|{peptide}" for peptide in peptides],
            **{name: [None] * 4 for name in empty},
            "Global Precursor Q Value": list(q_values.values()),
            "Library Precursor Q Value": [0.5] * 4,
            **{f"R1 {name}": [1.0] * 4 for name in measured},
            "R1 Intensity": [1000.0] * 4,
        }
    ).write_csv(data, separator="\t")
    parameters = tmp_path / "fragpipe.workflow"
    parameters.write_text(FRAGPIPE_25, encoding="utf-8")
    parsed = (
        ParseRuleCompiler.detect(data, parameters, requested_levels=("peptidoform_ion",))
        .compile()
        .parse()
    )

    result = EntrapmentAnalyzer(
        load_packaged_entrapment_module("entrapment_dia_astral"), _fasta(fasta)
    ).analyze(parsed)

    assert list(result.scores) == ["var.q_value"]
    # CCCK loses to its target AAAK; EEEK beats DDDK.
    assert result.scores["var.q_value"].paired_FDP == (2 + 2) / 4


def test_a_result_scored_once_refuses_a_second_scoring(tmp_path: Path) -> None:
    data, parameters, fasta = _write_inputs(tmp_path)
    parsed = (
        ParseRuleCompiler.detect(data, parameters, requested_levels=("peptidoform_ion",))
        .compile()
        .parse()
    )
    analyzer = EntrapmentAnalyzer(
        load_packaged_entrapment_module("entrapment_dia_astral"), _fasta(fasta)
    )
    scored = analyzer.analyze(parsed).parsed

    with pytest.raises(ValueError, match="already exist"):
        analyzer.analyze(scored)


def test_only_packaged_entrapment_modules_load() -> None:
    with pytest.raises(ValueError, match="unknown packaged entrapment module"):
        load_packaged_entrapment_module("dia_astral")


def test_cli_run_entrapment_writes_a_scored_result(tmp_path: Path) -> None:
    data, parameters, fasta = _write_inputs(tmp_path)
    target = tmp_path / "scored.h5ad"
    timings = tmp_path / "timings"
    scores = tmp_path / "scores.json"

    status = app(
        [
            "run",
            "entrapment",
            str(data),
            str(fasta),
            "--params",
            str(parameters),
            "--output",
            str(target),
            "--timings-dir",
            str(timings),
            "--scores",
            str(scores),
        ],
        exit_on_error=False,
        result_action="return_value",
    )

    assert status == 0
    datapoints = json.loads(scores.read_text())
    assert sorted(datapoints) == ["layers.q_value", "var.library_q_value", "var.q_value"]
    assert datapoints["var.library_q_value"]["paired_FDP"] == 5 / 6
    assert {"software_name", "precursor_mass_tolerance", "fdp_curve"} <= set(
        datapoints["layers.q_value"]
    )
    stored = read_parsed_levels(target).levels["peptidoform_ion"].metadata["proteobench"]
    assert isinstance(stored, dict)
    record = stored["result"]
    assert isinstance(record, dict)
    entrapment = record["entrapment"]
    assert isinstance(entrapment, dict)
    library = entrapment["var.library_q_value"]
    assert isinstance(library, dict)
    assert library["paired_FDP"] == 5 / 6
    benchmark = json.loads((timings / "apb-proteobench.benchmark.timings.json").read_text())
    assert [phase["name"] for phase in benchmark["phases"]] == ["load_module", "analyze", "write"]


def test_custom_entrapment_scores_one_submission_without_search_parameters(tmp_path: Path) -> None:
    _, _, fasta = _write_inputs(tmp_path)
    data = tmp_path / "custom.csv"
    data.write_text(
        "Peptide\tSequence\tCharge\tQ-Value\n"
        "AAAK\tAAAK\t2\t0\n"
        "CCCK\tCCCK\t2\t0.002\n"
        "DDDK\tDDDK\t2\t0.003\n"
        "EEEK\tEEEK\t2\t0.003\n"
        "GGMC\tGGMC[Carbamidomethyl]\t2\t0.004\n"
        "HHHC\tHHHC[Carbamidomethyl]\t2\t0.005\n",
        encoding="utf-8",
    )
    target = tmp_path / "custom.h5ad"
    scores = tmp_path / "scores.json"
    status = app(
        [
            "run",
            "entrapment",
            str(data),
            str(fasta),
            "--software",
            "pb_custom_entrapment",
            "--output",
            str(target),
            "--scores",
            str(scores),
        ],
        exit_on_error=False,
        result_action="return_value",
    )
    assert status == 0
    datapoints = json.loads(scores.read_text())
    assert set(datapoints) == {"layers.q_value"}
    point = datapoints["layers.q_value"]
    assert point["software_name"] == "Custom"
    assert point["nr_id_features"] == 6
    assert point["paired_FDP"] == 3 / 6
    ion = read_parsed_levels(target).levels["peptidoform_ion"]
    assert ion.primary_layer_name == "Q_Value"
    assert "abundance" not in ion.layers["Q_Value"].semantic_roles
    assert ion.layers["Q_Value"].wide().to_series().min() == 0.0
