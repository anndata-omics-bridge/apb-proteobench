"""Translate between APB storage-neutral results and ProteoBench calculation values."""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass, replace
from typing import Literal, cast
from urllib.parse import quote

import numpy as np
import pandas as pd
import polars as pl
from apb2.api import JsonValue, ParsedLevel, ParsedLevels
from apb_catalog.api import DataCatalog, ResolutionSnapshot, UnresolvedField, attach_snapshot
from numpy.typing import NDArray

from apb_proteobench.annotation import PROTEOBENCH_SCHEMA_VERSION
from apb_proteobench.calculation.contracts import QuantitativeLevelInput
from apb_proteobench.calculation.intermediate import align_runs
from apb_proteobench.calculation.metrics import (
    PROTEOBENCH_COMPATIBILITY_VERSION,
    PROTEOBENCH_SOURCE_REVISION,
)
from apb_proteobench.configuration.schema import AbundanceNormalization, ModuleSettings
from apb_proteobench.workflow import ProteoBenchResult

_STORAGE_KEY = "proteobench"
_DIAGNOSTICS_PREFIX = f"{_STORAGE_KEY}:"
ABUNDANCE_CATALOGUE = "abundance_alpha"
"""The apb-catalog set saying what each abundance layer measures and whether it is normalized."""
ABUNDANCE_KEYS: dict[AbundanceNormalization, str] = {
    "none": "intensity",
    "run_setting": "normalized_intensity",
}
"""The ``abundance`` key that names each module normalization."""
type ProteinSource = Literal["matched", "vendor"]
"""Which proteins decide a feature's species and contaminants, both resolved by apb-fasta.

``matched``: the FASTA proteins containing the peptide; ``vendor``: the proteins the vendor
reports for it, as ProteoBench decides.
"""
PROTEIN_SETS: dict[ProteinSource, str] = {
    "matched": "proteobench_fasta_alpha",
    "vendor": "proteobench_vendor_alpha",
}
"""The apb-catalog set each protein source reads organisms, contaminants, decoys and proteins
from; both sets have the same keys."""
_PREFIXES: dict[ProteinSource, str] = {"matched": "pbf", "vendor": "pbv"}
"""Each set's prefix: a prefixed key never falls back to a vendor column of the key's name."""
_VENDOR_CONTAMINANT_KEYS: dict[ProteinSource, tuple[str, ...]] = {
    "matched": (),
    "vendor": ("contaminant_vendor",),
}
"""The contaminant keys the vendor marks, ORed with apb-fasta's ``contaminant_fasta``."""


@dataclass(frozen=True, slots=True)
class ResolvedRoles:
    """Logical APB columns and layer selected for one calculation."""

    proteins: str
    feature: str
    intensity: str

    def as_json(self) -> dict[str, JsonValue]:
        """Return portable role locations."""
        return {
            "Proteins": f"var:{self.proteins}",
            "feature": f"var:{self.feature}",
            "Intensity": f"layer:{self.intensity}",
            "Sample name": "obs:sample_name",
            "Condition": "obs:condition",
        }


@dataclass(frozen=True, slots=True)
class ExtractedProteoBenchLayer:
    """One layer's calculation input paired with its persisted APB role resolution."""

    level_name: str
    layer_name: str
    calculation: QuantitativeLevelInput
    roles: ResolvedRoles


@dataclass(frozen=True, slots=True)
class ScoredLayerResult:
    """One selected layer's roles, protein source, persisted slot, and completed analysis."""

    level_name: str
    layer_name: str
    diagnostics_slot: str
    roles: ResolvedRoles
    proteins: ProteinSource
    analysis: ProteoBenchResult


@dataclass(frozen=True, slots=True)
class ModuleLayer:
    """The layer a module's abundance normalization selects, and the catalogue's answer.

    ``found`` is false when the catalogue has no such layer, or cannot say; the level's primary
    layer is then scored instead.
    """

    name: str
    found: bool
    snapshot: ResolutionSnapshot


@dataclass(frozen=True, slots=True)
class SubmissionContent:
    """Selected quantitative content used for a new ProteoBot upload identity."""

    matrix: NDArray[np.float32] | NDArray[np.float64]
    feature_ids: pd.Index
    reported_proteins: pd.Series
    raw_files: tuple[str, ...]
    conditions: tuple[str, ...]
    settings: Mapping[str, object]


def submission_content(
    parsed: ParsedLevels, configuration: ModuleSettings, scored: ScoredLayerResult
) -> SubmissionContent:
    """Return the quantities, runs and settings one scored layer contributes to a submission."""
    source = extract_layer(parsed, configuration, scored.layer_name, scored.proteins).calculation
    if not isinstance(source.matrix, np.ndarray):
        raise TypeError("APB2 layer extraction did not produce a dense matrix")
    design = align_runs(source.observations, configuration)
    unset = configuration.general.abundance_normalization is None
    # A module without the setting hashes as it did before the setting existed.
    settings: dict[str, object] = configuration.model_dump(
        mode="json",
        exclude={"samples": True, "general": {"abundance_normalization"}} if unset else {"samples"},
    )
    settings["proteins"] = scored.proteins
    settings["source_revision"] = PROTEOBENCH_SOURCE_REVISION
    settings["diagnostic_method"] = scored.analysis.diagnostic_method
    settings["scoring_method"] = scored.analysis.scoring_method
    return SubmissionContent(
        matrix=source.matrix,
        feature_ids=source.feature_ids,
        reported_proteins=source.reported_proteins,
        raw_files=design.raw_files,
        conditions=tuple(design.conditions),
        settings=settings,
    )


def embedded_configuration(parsed: ParsedLevels, /) -> ModuleSettings:
    """Read the normalized module configuration contributed during annotation."""
    proteobench = _object(parsed.metadata.get(_STORAGE_KEY), "ProteoBench metadata")
    provenance = _object(proteobench.get("provenance"), "ProteoBench provenance")
    details = _object(provenance.get("annotation"), "ProteoBench annotation provenance")
    configuration = _object(details.get("configuration"), "ProteoBench configuration")
    document = dict(configuration)
    sample_columns = _object(document.get("samples"), "ProteoBench sample configuration")
    raw_files = _string_list(sample_columns.get("raw_file"), "sample raw_file")
    sample_names = _string_list(sample_columns.get("sample_name"), "sample sample_name")
    conditions = _string_list(sample_columns.get("condition"), "sample condition")
    if not (len(raw_files) == len(sample_names) == len(conditions)):
        raise ValueError("embedded ProteoBench sample columns have different lengths")
    document["samples"] = [
        {"raw_file": raw_file, "sample_name": sample_name, "condition": condition}
        for raw_file, sample_name, condition in zip(
            raw_files,
            sample_names,
            conditions,
            strict=True,
        )
    ]
    return ModuleSettings.model_validate(document)


def select_layers(
    parsed: ParsedLevels,
    configuration: ModuleSettings,
    layers: Sequence[str] | None = None,
    /,
) -> tuple[str, ...]:
    """Name the abundance layers to score on the configured level; ``None`` is all of them."""
    level = _configured_level(parsed, configuration)
    _require_available_storage(level)
    return level.abundance_layers(layers)


def module_layer(parsed: ParsedLevels, configuration: ModuleSettings, /) -> ModuleLayer | None:
    """Find the layer the module's abundance normalization asks for; ``None`` if it asks none.

    That is the configured level's layer of the key that names that normalization in
    apb-catalog's ``abundance`` set: ``intensity`` for ``none``, ``normalized_intensity`` for
    ``run_setting``. When the set has none, or cannot say, the level's primary layer stands
    in and the answer is marked not found. An ambiguous answer raises ``UnresolvedField``.
    """
    normalization = configuration.general.abundance_normalization
    if normalization is None:
        return None
    level_name = configuration.general.level
    level = _configured_level(parsed, configuration)
    catalog = DataCatalog(parsed, ABUNDANCE_CATALOGUE)
    layers = catalog.levels[level_name].layers
    key = ABUNDANCE_KEYS[normalization]
    try:
        name = layers.name(key) if key in layers else None
    except UnresolvedField as error:
        if error.resolution.status != "unknown":
            raise
        name = None
    return ModuleLayer(
        name=level.primary_layer_name if name is None else name,
        found=name is not None,
        snapshot=catalog.snapshot(),
    )


def _configured_level(parsed: ParsedLevels, configuration: ModuleSettings, /) -> ParsedLevel:
    level_name = configuration.general.level
    try:
        return parsed.levels[level_name]
    except KeyError as error:
        raise ValueError(
            f"embedded ProteoBench configuration selects unavailable level {level_name!r}"
        ) from error


def extract_layer(
    parsed: ParsedLevels,
    configuration: ModuleSettings,
    layer_name: str,
    proteins: ProteinSource,
    /,
) -> ExtractedProteoBenchLayer:
    """Extract one layer from the configured level as typed scientific input."""
    level_name = configuration.general.level
    try:
        level = parsed.levels[level_name]
    except KeyError as error:
        raise ValueError(
            f"embedded ProteoBench configuration selects unavailable level {level_name!r}"
        ) from error
    _require_layer(level, layer_name)
    feature = _single_feature_key(level)
    found, _ = _protein_inputs(parsed, level_name, proteins)
    matrix = (
        level.layers[layer_name].quantitative_values().to_numpy().astype(np.float64, copy=False).T
    )
    return ExtractedProteoBenchLayer(
        level_name=level_name,
        layer_name=layer_name,
        calculation=QuantitativeLevelInput(
            observations=level.obs.frame.to_pandas(),
            matrix=matrix,
            feature_ids=pd.Index(level.var.frame.get_column(feature).cast(pl.String).to_list()),
            reported_proteins=found.proteins.to_pandas(),
            matched_organisms=found.organisms.to_pandas(),
            contaminants=found.contaminants,
            decoys=found.decoys,
            level=level_name,
        ),
        roles=ResolvedRoles(
            proteins=found.proteins_field,
            feature=feature,
            intensity=layer_name,
        ),
    )


@dataclass(frozen=True, slots=True)
class _ProteinInputs:
    """What one protein source's catalog set answers on the scored level."""

    organisms: pl.Series
    contaminants: NDArray[np.bool_]
    decoys: NDArray[np.bool_]
    proteins: pl.Series
    proteins_field: str
    """The field ``proteins`` names in the level's ``var`` slot; ``table/column`` in ``varm``."""


def _protein_inputs(
    parsed: ParsedLevels, level_name: str, proteins: ProteinSource, /
) -> tuple[_ProteinInputs, DataCatalog]:
    """Read organisms, contaminants, decoys and proteins through the source's catalog set.

    ``organisms``, ``contaminant_fasta`` and ``proteins`` are required: the lookup raises, and
    names ``apb-fasta verify-peptides`` when it has not run. ``decoy`` and the vendor's
    contaminant keys have a row only for vendors whose rule reads the mark; without one the
    vendor marks none, and every feature is false. Returns the catalog too, whose snapshot
    records these lookups.
    """
    prefix = _PREFIXES[proteins]
    catalog = DataCatalog(parsed, PROTEIN_SETS[proteins])
    var = catalog.levels[level_name].var
    rows = parsed.levels[level_name].var.frame.height
    contaminants = _flags(var[f"{prefix}:contaminant_fasta"])
    for key in _VENDOR_CONTAMINANT_KEYS[proteins]:
        contaminants = contaminants | _marked(var.get(f"{prefix}:{key}"), rows)
    found = _ProteinInputs(
        organisms=var[f"{prefix}:organisms"],
        contaminants=contaminants,
        decoys=_marked(var.get(f"{prefix}:decoy"), rows),
        proteins=var[f"{prefix}:proteins"],
        proteins_field=var.name(f"{prefix}:proteins"),
    )
    return found, catalog


def _flags(values: pl.Series) -> NDArray[np.bool_]:
    """A boolean column as a NumPy mask."""
    return values.to_numpy()


def _marked(values: pl.Series | None, rows: int) -> NDArray[np.bool_]:
    """A vendor mark the catalog answers, or no mark on any feature when it has no row."""
    return np.zeros(rows, dtype=np.bool_) if values is None else _flags(values)


def persist_results(
    parsed: ParsedLevels,
    results: Mapping[str, ScoredLayerResult],
    chosen: ModuleLayer | None = None,
    /,
) -> ParsedLevels:
    """Return a copy with every selected layer's diagnostics and scores attached.

    ``chosen``, the layer a module's abundance normalization selected, adds a summary entry
    that needs attention when the catalogue did not find it, and stores the catalogue's
    snapshot under ``metadata["catalog"]["abundance_alpha"]``. The protein source's set
    snapshot, recording the organisms, contaminants, decoys and proteins it answered, is stored
    under its set's name.
    """
    if not results:
        raise ValueError("cannot persist an empty ProteoBench layer result")
    first = next(iter(results.values()))
    level = parsed.levels[first.level_name]
    _require_available_storage(level)
    varm = dict(level.varm)
    layer_records: dict[str, JsonValue] = {}
    for selected in results.values():
        result = selected.analysis
        diagnostics = pl.from_pandas(
            result.diagnostics.varm.reset_index(drop=True),
            include_index=False,
        )
        if diagnostics.height != level.var.frame.height:
            raise ValueError(
                f"ProteoBench diagnostics for layer {selected.layer_name!r} "
                "do not align to the APB variable axis"
            )
        varm[selected.diagnostics_slot] = diagnostics
        layer_records[_metadata_layer_key(selected.layer_name)] = _layer_result_record(
            selected,
        )
    level_metadata = deepcopy(level.metadata)
    tool = _tool_section(level_metadata)
    _object_field(tool, "result")["scoring"] = layer_records
    summary = _list_field(tool, "summary")
    summary.extend(entry for selected in results.values() for entry in _scoring_summary(selected))
    if chosen is not None:
        summary.append(_module_layer_summary(chosen))
    _list_field(tool, "details").extend(
        {"slot": "varm", "name": selected.diagnostics_slot} for selected in results.values()
    )
    root_metadata = deepcopy(parsed.metadata)
    root_tool = _tool_section(root_metadata)
    root_tool["schema_version"] = PROTEOBENCH_SCHEMA_VERSION
    provenance = root_tool.setdefault("provenance", {})
    if not isinstance(provenance, dict):
        raise ValueError("ProteoBench provenance must be an object")
    if "scoring" in provenance:
        raise ValueError("ProteoBench scoring provenance already exists; refusing to overwrite")
    provenance["scoring"] = _result_record(results)
    levels = dict(parsed.levels)
    levels[first.level_name] = replace(level, varm=varm, metadata=level_metadata)
    scored = replace(
        parsed,
        levels=levels,
        uns=deepcopy(parsed.uns),
        metadata=root_metadata,
        annotation_tables=deepcopy(parsed.annotation_tables),
        feature_relations=deepcopy(parsed.feature_relations),
    )
    _, proteins = _protein_inputs(parsed, first.level_name, first.proteins)
    scored = attach_snapshot(scored, proteins.snapshot())
    return scored if chosen is None else attach_snapshot(scored, chosen.snapshot)


def diagnostics_slot(layer_name: str, /) -> str:
    """Return the logical APB ``varm`` slot for one layer's diagnostics."""
    return f"{_DIAGNOSTICS_PREFIX}{layer_name}"


def _result_record(results: Mapping[str, ScoredLayerResult]) -> dict[str, JsonValue]:
    first = next(iter(results.values()))
    first_result = first.analysis
    return {
        "compatibility_version": PROTEOBENCH_COMPATIBILITY_VERSION,
        "source_revision": PROTEOBENCH_SOURCE_REVISION,
        "proteins": first.proteins,
        "layers": list(results),
        "diagnostic_method": cast(dict[str, JsonValue], first_result.diagnostic_method),
        "scoring_method": cast(dict[str, JsonValue], first_result.scoring_method),
    }


def _layer_result_record(
    result: ScoredLayerResult,
) -> dict[str, JsonValue]:
    score_document = json.loads(result.analysis.scores.model_dump_json())
    if not isinstance(score_document, dict):
        raise TypeError("ProteoBench result serialization did not produce JSON objects")
    return {
        "layer_name": result.layer_name,
        "column_roles": result.roles.as_json(),
        "scores": cast(dict[str, JsonValue], score_document),
    }


def _scoring_summary(result: ScoredLayerResult) -> list[JsonValue]:
    """One layer's headline scores: features scored and the global epsilon errors.

    A score ProteoBench leaves undefined is stored as ``null`` and needs attention.
    """
    scores = result.analysis.scores
    layer = result.layer_name
    entries: list[JsonValue] = [
        {
            "name": "features",
            "label": "Features scored",
            "value": scores.nr_feature,
            "unit": "features",
            "status": "ok" if scores.nr_feature else "attention",
            "layer": layer,
        }
    ]
    for name, label, value in (
        ("median_abs_epsilon_global", "Median absolute epsilon", scores.median_abs_epsilon_global),
        ("mean_abs_epsilon_global", "Mean absolute epsilon", scores.mean_abs_epsilon_global),
    ):
        defined = math.isfinite(value)
        entries.append(
            {
                "name": name,
                "label": label,
                "value": value if defined else None,
                "unit": "log2 ratio",
                "status": "ok" if defined else "attention",
                "layer": layer,
            }
        )
    return entries


def _module_layer_summary(chosen: ModuleLayer) -> JsonValue:
    """Whether the catalogue found the module's layer; if not, the primary layer was scored."""
    return {
        "name": "abundance_normalization",
        "label": "Layer with the module's abundance normalization found",
        "value": chosen.found,
        "unit": "found",
        "status": "ok" if chosen.found else "attention",
        "layer": chosen.name,
    }


def _single_feature_key(level: ParsedLevel) -> str:
    if len(level.var.key_columns) != 1:
        raise ValueError(
            "ProteoBench scoring currently requires one APB variable key; "
            f"got {list(level.var.key_columns)}"
        )
    return level.var.key_columns[0]


def _require_available_storage(level: ParsedLevel) -> None:
    if any(name == _STORAGE_KEY or name.startswith(_DIAGNOSTICS_PREFIX) for name in level.varm):
        raise ValueError("ProteoBench diagnostics already exist; refusing to overwrite them")
    tool = level.metadata.get(_STORAGE_KEY, {})
    if not isinstance(tool, dict):
        raise ValueError("ProteoBench metadata must be an object")
    if "scoring" in _object_field(dict(tool), "result"):
        raise ValueError("ProteoBench scoring already exists; refusing to overwrite scores")


def _tool_section(metadata: dict[str, JsonValue]) -> dict[str, JsonValue]:
    tool = metadata.setdefault(_STORAGE_KEY, {})
    if not isinstance(tool, dict):
        raise ValueError("ProteoBench metadata must be an object")
    return tool


def _object_field(record: dict[str, JsonValue], name: str) -> dict[str, JsonValue]:
    value = record.setdefault(name, {})
    if not isinstance(value, dict):
        raise ValueError(f"ProteoBench record field {name!r} must be an object")
    return value


def _list_field(record: dict[str, JsonValue], name: str) -> list[JsonValue]:
    value = record.setdefault(name, [])
    if not isinstance(value, list):
        raise ValueError(f"ProteoBench record field {name!r} must be a list")
    return value


def _metadata_layer_key(layer_name: str, /) -> str:
    """Encode one logical layer name as an HDF5-safe metadata mapping key."""
    return quote(layer_name, safe="")


def _require_layer(level: ParsedLevel, name: str, /) -> None:
    if name not in level.layers:
        raise ValueError(f"configured APB level has no layer {name!r}")


def _object(value: JsonValue | None, role: str) -> dict[str, JsonValue]:
    if not isinstance(value, dict):
        raise ValueError(f"{role} is absent or is not an object; run annotation first")
    return value


def _string_list(value: JsonValue | None, role: str) -> list[str]:
    if not isinstance(value, list) or not all(isinstance(item, str) for item in value):
        raise ValueError(f"{role} is absent or is not a string list")
    return cast(list[str], value)
