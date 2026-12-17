from copy import deepcopy

import pandas as pd
import pytest

from pichanalysis.core.column_mapping import (
    experimental_design, save_mapping, suggest_column, validate_mapping,
)
from pichanalysis.core.differential_preparation import (
    DifferentialPreparationError, PreparationParameters, prepare_run,
)
from pichanalysis.core.importer import import_into_project
from pichanalysis.core.project import create_project, open_project


def configured_columns():
    columns = {"Protein IDs": {"role": "identifier", "identifier_type": "uniprot",
        "primary_identifier": True, "detection": {}}}
    for condition, count in (("Reference", 2), ("Exposure", 3), ("Recovery", 1)):
        for replicate in range(1, count + 1):
            name = f"{condition}_{replicate}"
            columns[name] = {"role": "quantification", "condition": condition,
                "replicate": str(replicate), "sample": name,
                "quantification_type": "lfq_intensity", "replicate_type": "biological",
                "biological_replicate": str(replicate), "value_scale": "linear",
                "prior_normalization": "none", "zero_policy": "missing",
                "missing_policy": "blank_is_missing", "detection": {}}
    columns["Peptide count"] = {"role": "evidence"}
    return columns


def test_design_identity_and_unequal_replicates_persist(tmp_path):
    project = create_project(tmp_path, "Study")
    columns = configured_columns()
    assert save_mapping(project, columns, {"experiment_name": "My experiment",
        "dataset_name": "Pilot table"}).valid
    first = experimental_design(project)
    assert len(first["quantification_columns"]) == 6
    assert first["conditions"] == ["Exposure", "Recovery", "Reference"]
    assert first["experiment"]["name"] == "My experiment"
    assert first["dataset_name"] == "Pilot table"
    assert len({item["sample_id"] for item in first["quantification_columns"]}) == 6
    reopened = open_project(project.root)
    assert experimental_design(reopened) == first
    save_mapping(reopened, deepcopy(reopened.config["columns"]))
    assert experimental_design(reopened)["quantification_columns"] == first["quantification_columns"]


def test_reimport_preserves_previous_dataset_configuration(tmp_path):
    project = create_project(tmp_path, "Study")
    source = tmp_path / "first.csv"
    source.write_text("Protein IDs,A_1\nP12345,10\n", encoding="utf-8")
    import_into_project(project, source)
    columns = {"Protein IDs": {"role": "identifier", "identifier_type": "uniprot",
        "primary_identifier": True, "detection": {}},
        "A_1": {"role": "quantification", "condition": "A", "replicate": "1",
            "quantification_type": "lfq_intensity", "detection": {}}}
    save_mapping(project, columns, {"experiment_name": "Study", "dataset_name": "First"})
    old_id = project.config["input"]["dataset_id"]
    second = tmp_path / "second.csv"
    second.write_text("Protein IDs,B_1\nP12345,20\n", encoding="utf-8")
    import_into_project(project, second)
    assert project.config["input"]["dataset_id"] != old_id
    assert project.config["dataset_history"][-1]["input"]["dataset_id"] == old_id
    assert project.config["dataset_history"][-1]["columns"]["A_1"]["condition"] == "A"
    assert (project.root / project.config["dataset_history"][-1]["input"]["processed_file"]).is_file()


def test_mapping_rejects_technical_without_biological_group_and_warns_mixed():
    columns = configured_columns()
    columns["Reference_1"]["replicate_type"] = "technical"
    columns["Reference_1"]["biological_replicate"] = ""
    assert any("biological replicate group" in error for error in validate_mapping(columns).errors)
    columns["Reference_1"]["biological_replicate"] = "1"
    columns["Exposure_1"]["quantification_type"] = "spectral_count"
    assert any("Multiple quantification methods" in warning for warning in validate_mapping(columns).warnings)
    columns["Exposure_2"]["value_scale"] = "log2"
    assert any("Multiple value scales" in warning for warning in validate_mapping(columns).warnings)


def test_evidence_suggestion_and_technical_differential_block(tmp_path):
    assert suggest_column("Peptide count", pd.Series([2, 3])).role == "evidence"
    project = create_project(tmp_path, "Study")
    source = tmp_path / "table.csv"
    source.write_text("Protein IDs,A1,A2,B1,B2\nP12345,10,11,12,13\n", encoding="utf-8")
    import_into_project(project, source)
    columns = {name: {"role": "quantification", "condition": name[0],
        "replicate": name[1], "quantification_type": "lfq_intensity",
        "replicate_type": "biological", "biological_replicate": name[1],
        "value_scale": "linear", "detection": {}}
        for name in ("A1", "A2", "B1", "B2")}
    columns["Protein IDs"] = {"role": "identifier", "identifier_type": "uniprot",
        "primary_identifier": True, "detection": {}}
    columns["A2"]["replicate_type"] = "technical"
    save_mapping(project, columns)
    params = PreparationParameters("A", "B", ("A1", "A2", "B1", "B2"))
    with pytest.raises(DifferentialPreparationError, match="Technical replicates"):
        prepare_run(project, "blocked", params)
    columns["A2"]["replicate_type"] = "biological"
    columns["A2"]["biological_replicate"] = "1"
    save_mapping(project, columns)
    with pytest.raises(DifferentialPreparationError, match="same biological replicate"):
        prepare_run(project, "blocked", params)


def test_data_page_reviews_and_reuses_previous_mapping(tmp_path, monkeypatch):
    from PySide6.QtWidgets import QApplication, QInputDialog
    from pichanalysis.ui.data_page import DataPage

    app = QApplication.instance() or QApplication([])
    project = create_project(tmp_path, "Study")
    previous = configured_columns()
    project.config["dataset_history"] = [{"input": {"dataset_id": "earlier", "dataset_name": "Earlier"},
        "columns": previous}]
    page = DataPage()
    page.set_context(project)
    assert page.context_values()["experiment_name"] == "Study"
    page.set_mapping({name: {"role": "other"} for name in previous})
    monkeypatch.setattr(QInputDialog, "getItem", lambda *args, **kwargs: ("Earlier — earlier", True))
    page._reuse_previous()
    values = page.mapping_values()
    assert values["Reference_1"]["condition"] == "Reference"
    assert values["Reference_1"]["replicate_type"] == "biological"
    assert values["Peptide count"]["role"] == "evidence"
    assert "sample_id" not in values["Reference_1"]
    page.close()
