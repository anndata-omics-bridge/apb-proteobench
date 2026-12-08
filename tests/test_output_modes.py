"""Published files get the mode ``open()`` gives a new file, not ``mkstemp``'s owner-only one."""

from __future__ import annotations

import os
import stat
from collections.abc import Generator
from pathlib import Path

import pandas as pd
import pytest

from apb_proteobench.cli.result_performance import write_result_performance, write_scores
from apb_proteobench.cli.timings import write_tool_timings


@pytest.fixture
def umask_022() -> Generator[None]:
    previous = os.umask(0o022)
    yield
    os.umask(previous)


def _mode(path: Path) -> int:
    return stat.S_IMODE(path.stat().st_mode)


@pytest.mark.usefixtures("umask_022")
def test_timing_file_is_readable_by_others(tmp_path: Path) -> None:
    target = write_tool_timings(
        tmp_path / "apb-proteobench.benchmark.timings.json",
        tool="apb-proteobench",
        operation="benchmark",
        phases=[("score", 0.5)],
    )

    assert _mode(target) == 0o644


@pytest.mark.usefixtures("umask_022")
def test_scores_file_is_readable_by_others(tmp_path: Path) -> None:
    target = write_scores({"results": {}}, tmp_path / "scores.json")

    assert _mode(target) == 0o644


@pytest.mark.usefixtures("umask_022")
def test_result_performance_file_is_readable_by_others(tmp_path: Path) -> None:
    frame = pd.DataFrame(
        {
            "precursor ion": ["PEPTIDE/2"],
            "species": ["HUMAN"],
            "log_Intensity_mean_A": [20.0],
            "log_Intensity_mean_B": [20.0],
            "log_Intensity_std_A": [0.1],
            "log_Intensity_std_B": [0.1],
            "CV_A": [0.01],
            "CV_B": [0.01],
            "log2_A_vs_B": [0.0],
            "epsilon": [0.0],
        }
    )

    target = write_result_performance(frame, tmp_path / "result_performance.csv")

    assert _mode(target) == 0o644
