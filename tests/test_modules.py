"""Packaged ProteoBench module catalogue."""

from __future__ import annotations

import hashlib
import subprocess
import sys
from importlib.resources import as_file, files
from pathlib import Path

import pytest

from apb_proteobench.configuration.entrapment import load_packaged_entrapment_module
from apb_proteobench.configuration.load import (
    PACKAGED_MODULE_NAMES,
    SUPPORTED_MODULE_NAMES,
    load_packaged_module,
)

EXPECTED_SUPPORTED_MODULE_HASHES = {
    "dda_astral": "eb371b29702022d747ab781c0b4bfb32578a43206d270a905a614398ffbe2718",
    "dda_peptidoform": "f27fcdb89d53a06722282720fd16c89f627d9967036bb551dccc1f9a2cacce22",
    "dda_qexactive": "e7691630bf512306eecb88acc97e4408947e2274bec8ef3fd09bf8fbcb34b9b6",
    "dia_aif": "2a53c0e01b463187ba638b8466bcb683ca79e5490704d5a4df61fdd07ded65f6",
    "dia_astral": "6414f874ecae9295623737c69573e2028cf5e0da63440a1356a9d0f1bba290bb",
    "dia_astral_lowinput": "15ec1e2a6ece281624fcd28058ca9a70eeb4222d5ce0771db1e352cc5269612a",
    "dia_diapasef": "b80ee20aca19feead439e8af251717de2754f8875504728ceea44aac785bf8e8",
    "dia_plasma": "6fb4993be804e49bfe74b2aee56cc4e11bdda14235fe259393d6f675a7577c55",
    "dia_singlecell": "b70039c579fab5d0c054017d0294e7ac1da0a3cddf2c85c6de5dda66d759e639",
    "dia_timstof_lowinput": "2a82031a142e52b1fc5b9dc7ba290eb8c89af7c21c8517f2de2b75b99c6a90a1",
    "dia_zenotof": "71ace09125a534fe1d1ef6e09f4a15bffce96de9d50ebf9c9af15dcb56388f13",
}

EXPECTED_SDRF_HASHES = {
    "dda_astral": "d63efd1e9f0894ce025128c5e4b2e2e4f64ed626968ecf0da0d37db4ee223494",
    "dda_peptidoform": "ac1addb6e6ea42e58f89eb63d4d5e321830c8ca7e15c7a8228e17dbb70849cb5",
    "dda_qexactive": "ac1addb6e6ea42e58f89eb63d4d5e321830c8ca7e15c7a8228e17dbb70849cb5",
    "dia_aif": "fdf5165d3e3ec79442a915193c24931920b9809262a12c466cdb198250783a76",
    "dia_astral": "9979dd3ebbdc04f6820a5b6866a139fb9aa61da95c402820f0f63dd8606ccb0e",
    "dia_astral_lowinput": "fc33a9c48700c49a4171ddbd2cdacf806683f65b5a4c437fd232aafade13da02",
    "dia_diapasef": "b5b9f831b143539cc42dbd13f6c78a6096e069f3cfdf6071d6a99f24c3321171",
    "dia_plasma": "43c9142f635086db339357fa395a46c031cd57a350df0e7a681a9d31f48cf027",
    "dia_singlecell": "36ae5f085ef283eef9798760432bcfdcc12b52a5c3b3bafd0a475ff3d19431e3",
    "dia_timstof_lowinput": "c6aba461654e9e1daf32f9785e35359884b9ec6ca35c976a5bd1ac27ba35c532",
    "dia_zenotof": "08a2a0a964a998b7347a3ec38dd80789437ac24d612ded4f39d15722839ac7e9",
}

EXPECTED_PACKAGED_MODULE_HASHES = {
    **EXPECTED_SUPPORTED_MODULE_HASHES,
    "denovo_dda_hcd": "d53cd86c02228c57cc35aba996e44c4739ce49e4de8fe57bf556a266d18460b7",
    "entrapment_dia_astral": ("6cdfa2aea68370b59dd18cd57b41621da5b6391867f0ec502ab6418981032a32"),
}


def test_every_supported_module_is_packaged_validated_and_pinned() -> None:
    assert tuple(EXPECTED_SUPPORTED_MODULE_HASHES) == SUPPORTED_MODULE_NAMES

    loaded = {name: load_packaged_module(name) for name in SUPPORTED_MODULE_NAMES}

    assert {name: module.source.sha256 for name, module in loaded.items()} == (
        EXPECTED_SUPPORTED_MODULE_HASHES
    )
    assert {name: module.source.sdrf.sha256 for name, module in loaded.items()} == (
        EXPECTED_SDRF_HASHES
    )
    assert {module.settings.general.level for module in loaded.values()} == {
        "peptidoform_ion",
        "peptidoform",
    }
    assert all(
        len(module.settings.samples) == module.settings.general.max_nr_observed
        for module in loaded.values()
    )
    assert {module.source.format for module in loaded.values()} == {"proteobench-module-toml-sdrf"}


def test_every_upstream_module_document_is_packaged_and_pinned() -> None:
    assert tuple(EXPECTED_PACKAGED_MODULE_HASHES) == PACKAGED_MODULE_NAMES

    module_resources = files("apb_proteobench.data.modules")
    hashes = {
        name: hashlib.sha256(module_resources.joinpath(f"{name}.toml").read_bytes()).hexdigest()
        for name in PACKAGED_MODULE_NAMES
    }

    assert hashes == EXPECTED_PACKAGED_MODULE_HASHES


def test_packaged_ratios_preserve_plot_colors() -> None:
    ratios = load_packaged_module("dda_qexactive").settings.species_expected_ratio

    assert ratios["YEAST"].color == "#88ccef"


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("dda_qexactive", {"YEAST": 2.0, "ECOLI": 0.25, "HUMAN": 1.0}),
        ("dia_astral_lowinput", {"YEAST": 2.0, "ECOLI": 0.25, "HUMAN": 1.0}),
        ("dia_timstof_lowinput", {"YEAST": 2.0, "ECOLI": 0.25, "HUMAN": 1.0}),
        ("dia_singlecell", {"YEAST": 0.2, "HUMAN": 1.2}),
        ("dia_plasma", {"YEAST": 1 / 3, "ECOLI": 2.0, "HUMAN": 1.0}),
    ],
)
def test_packaged_ratios_are_quotients_of_sdrf_species_quantities(
    name: str,
    expected: dict[str, float],
) -> None:
    settings = load_packaged_module(name).settings

    assert {
        species: ratio.a_vs_b for species, ratio in settings.species_expected_ratio.items()
    } == expected
    assert list(settings.species_mapper) == [f"_{species}" for species in expected]


@pytest.mark.parametrize(
    ("name", "specific_assay"),
    [("dia_astral_lowinput", "HYEA_QC_B20"), ("dia_timstof_lowinput", "HYEA_QC_B19")],
)
def test_low_input_uses_the_instrument_design_and_six_of_twelve_cutoff(
    name: str, specific_assay: str
) -> None:
    settings = load_packaged_module(name).settings
    assert settings.general.default_cutoff_min_feature == 6
    assert settings.general.max_nr_observed == 12
    assert settings.general.level == "peptidoform_ion"
    assays = {sample.sample_name: sample.condition for sample in settings.samples}
    assert assays[specific_assay] == "A"
    assert list(assays.values()).count("A") == list(assays.values()).count("B") == 6


def test_peptidoform_module_names_the_qexactive_raw_files() -> None:
    peptidoform = load_packaged_module("dda_peptidoform").settings.samples
    qexactive = load_packaged_module("dda_qexactive").settings.samples

    assert [sample.raw_file for sample in peptidoform] == [sample.raw_file for sample in qexactive]
    assert peptidoform[0].raw_file_aliases == ["abundance_A_1", "A_1"]


@pytest.mark.parametrize("name", [*EXPECTED_SDRF_HASHES, "entrapment_dia_astral"])
def test_packaged_sdrf_passes_the_sdrf_proteomics_validator(name: str) -> None:
    resource = files("apb_proteobench.data.modules").joinpath(f"{name}.sdrf.tsv")
    templates = ["-t", "ms-proteomics"]
    if "Data-independent acquisition" in resource.read_text(encoding="utf-8"):
        templates += ["-t", "dia-acquisition"]
    validator = Path(sys.executable).with_name("parse_sdrf")

    with as_file(resource) as path:
        completed = subprocess.run(
            [str(validator), "validate-sdrf", "-s", str(path), *templates, "--use_ols_cache_only"],
            capture_output=True,
            check=False,
            text=True,
        )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Everything seems to be fine" in completed.stdout


@pytest.mark.parametrize(
    "name",
    ["denovo_dda_hcd", "entrapment_dia_astral"],
)
def test_packaged_but_unsupported_module_is_explicit(name: str) -> None:
    with pytest.raises(ValueError, match="is not supported by the quantitative scorer"):
        load_packaged_module(name)


def test_unknown_packaged_module_reports_available_names() -> None:
    with pytest.raises(ValueError, match="unknown packaged ProteoBench module 'missing'"):
        load_packaged_module("missing")


def test_entrapment_module_records_its_sdrf() -> None:
    module = load_packaged_entrapment_module("entrapment_dia_astral")

    assert module.sdrf == "entrapment_dia_astral.sdrf.tsv"
    assert module.sdrf_sha256 == "65b1edb018b1fc2a87ab3dfa0bb2e2cac7aa57a20289f014a3418a0a9cc80104"
