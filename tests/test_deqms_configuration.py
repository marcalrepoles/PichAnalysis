import pandas as pd
import pytest
from types import SimpleNamespace

from pichanalysis.core.differential_analysis import (
    DEqMSCountError, DEqMSUnavailableError, DifferentialParameters, prepare_run,
    run_differential_analysis,
)
from pichanalysis.core.differential_preparation import (
    PreparationParameters, run_differential_preparation,
)
from pichanalysis.core.r_runtime import RRuntime
from tests.smoke_differential_preparation import fixture_project


def test_deqms_requires_frozen_aligned_positive_counts(tmp_path):
    project, columns, path = fixture_project(tmp_path)
    frame = pd.read_csv(path)
    frame["Peptides used, minimum"] = list(range(1, len(frame) + 1))
    frame["Sequence coverage"] = [30] * len(frame)
    frame.to_csv(path, index=False)
    project.config["columns"]["Peptides used, minimum"] = {"role": "evidence"}
    project.config["columns"]["Sequence coverage"] = {"role": "evidence"}
    project.save()
    prepared = run_differential_preparation(project, RRuntime(), run_id="frozen",
        parameters=PreparationParameters("A", "B", tuple(columns)))
    assert (prepared["run_root"] / "input/evidence_columns.csv").is_file()
    base = dict(preparation_run_id="frozen", statistical_method="deqms",
        count_column="Peptides used, minimum", count_type="peptide",
        minimum_count_confirmed=True)
    with pytest.raises(DEqMSCountError, match="explicitly identified"):
        prepare_run(project, "unconfirmed", DifferentialParameters(**{**base, "minimum_count_confirmed": False}))
    with pytest.raises(DEqMSCountError, match="Select a frozen"):
        prepare_run(project, "coverage", DifferentialParameters(**{**base, "count_column": "Sequence coverage"}))
    run, _ = prepare_run(project, "valid", DifferentialParameters(**base))
    counts = pd.read_csv(run / "input/deqms_counts.csv")
    assert counts.feature_id.tolist() == prepared["tables"]["prepared_matrix"].feature_id.tolist()
    assert counts["count"].min() >= 1
    assert (run / "input/parameters.json").is_file()
    assert not (project.root / "analyses/Differential/Statistics/runs/unconfirmed").exists()
    assert not (project.root / "analyses/Differential/Statistics/runs/coverage").exists()
    class MissingPackageRuntime:
        def run(self, *args, **kwargs):
            return SimpleNamespace(returncode=1, stderr="DEQMS_UNAVAILABLE", stdout="")
    with pytest.raises(DEqMSUnavailableError, match="was not substituted"):
        run_differential_analysis(project, MissingPackageRuntime(), run_id="missing_pkg",
            parameters=DifferentialParameters(**base))
