from __future__ import annotations

import json
import zipfile

import pytest

from pichanalysis.core.localization_database import (LocalizationCancelled, LocalizationDatabase,
    compartments_url, parse_compartments, parse_hpa)


def hpa_fixture(tmp_path):
    tsv = tmp_path / "subcellular_location.tsv"
    tsv.write_text("Gene\tGene name\tReliability\tEnhanced\tSupported\tApproved\tUncertain\tGO id\n"
        "ENSG000001\tGENE1\tApproved\tNucleoplasm;Mitochondria\tGolgi apparatus\t\tVesicles\tGO:0005654;GO:0005739\n",
        encoding="utf-8")
    archive = tmp_path / "subcellular_location.tsv.zip"
    with zipfile.ZipFile(archive, "w") as bundle: bundle.write(tsv, tsv.name)
    return archive


def compartments_fixture(tmp_path, name="integrated"):
    path = tmp_path / f"human_compartment_{name}_full.tsv"
    path.write_text("9606.ENSP000001\tGENE1\tGO:0005739\tmitochondrion\t5.0\n"
                    "9606.ENSP000001\tGENE1\tGO:0005829\tcytosol\t3.2\n"
                    "9606.ENSP000002\tGENE1\tGO:0005654\tnucleoplasm\t4.0\n", encoding="utf-8")
    return path


def test_hpa_official_shape_multiple_locations_and_reliability(tmp_path):
    rows = parse_hpa(hpa_fixture(tmp_path))
    assert {row["location"] for row in rows} == {"Nucleoplasm", "Mitochondria", "Golgi apparatus", "Vesicles"}
    assert {row["evidence_category"] for row in rows} == {"Enhanced", "Supported", "Uncertain"}
    assert all(row["reliability"] == "Approved" and row["identifier"] == "ENSG000001" for row in rows)


def test_compartments_channels_scores_taxonomy_ambiguity_and_offline_query(tmp_path):
    integrated = compartments_fixture(tmp_path)
    knowledge = compartments_fixture(tmp_path, "knowledge")
    assert [row["score"] for row in parse_compartments(integrated, "integrated")][:2] == [5.0, 3.2]
    database = LocalizationDatabase(tmp_path / "databases", "compartments")
    snapshot = database.install_files({"integrated": integrated, "knowledge": knowledge},
        organism="human", version="weekly-test", source_urls={"integrated": compartments_url("human", "integrated")})
    manifest = database.manifest(snapshot)
    assert manifest["taxonomy_id"] == "9606" and manifest["go_propagation"] is True
    assert database.verify()
    result = database.query("9606.ENSP000001")
    assert {row["channel"] for row in result} == {"integrated", "knowledge"}
    assert {row["score"] for row in result} == {5.0, 3.2}
    assert all(row["propagated"] == 1 for row in result)
    assert database.query("GENE1") == []  # names are not silently treated as unambiguous protein IDs


def test_hpa_integrity_failed_update_cancellation_and_safe_removal(tmp_path):
    database = LocalizationDatabase(tmp_path / "databases", "hpa")
    first = database.install_files({"subcellular_location": hpa_fixture(tmp_path)}, version="26.0")
    assert database.active_snapshot() == first and database.verify()
    broken = tmp_path / "broken.tsv"
    broken.write_text("not\tthe\tofficial\tformat\n", encoding="utf-8")
    with pytest.raises(ValueError):
        database.install_files({"subcellular_location": broken}, version="future")
    assert database.active_snapshot() == first
    with pytest.raises(LocalizationCancelled):
        database.install_files({"subcellular_location": hpa_fixture(tmp_path)}, cancel_requested=lambda: True)
    assert database.active_snapshot() == first
    raw = first / "raw/subcellular_location.tsv.zip"
    raw.write_bytes(raw.read_bytes() + b"tamper")
    assert not database.verify()
    scientific = tmp_path / "project/results/result.csv"
    scientific.parent.mkdir(parents=True); scientific.write_text("result\n", encoding="utf-8")
    database.remove_snapshot(first.name)
    assert scientific.read_text() == "result\n" and database.active_snapshot() is None


def test_compartments_selection_contract():
    assert compartments_url("mouse", "knowledge").endswith("mouse_compartment_knowledge_full.tsv")
    with pytest.raises(ValueError, match="human only"):
        compartments_url("mouse", "experiments")
