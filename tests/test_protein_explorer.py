import json
import sqlite3

import pandas as pd
import pytest
from PySide6.QtWidgets import QApplication

import pichanalysis.core.protein_explorer as module
from pichanalysis.core.project import create_project, open_project
from pichanalysis.core.protein_explorer import ProteinExplorerService
from pichanalysis.ui.protein_explorer_page import ProteinExplorerPage


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def project_fixture(tmp_path, name="Explorer"):
    project = create_project(tmp_path, name)
    project.config.update({"organism_name": "Homo sapiens", "organism_tax_id": "9606"})
    project.config["input"].update({"processed_file": "input/processed/data.csv", "dataset_name": "Controlled"})
    project.config["columns"] = {
        "Protein": {"role": "identifier", "identifier_type": "uniprot", "primary_identifier": True},
        "A1": {"role": "quantification", "condition": "A", "replicate": "1",
               "replicate_type": "biological", "quantification_type": "LFQ", "value_scale": "log2"},
        "B1": {"role": "quantification", "condition": "B", "replicate": "1",
               "replicate_type": "technical", "quantification_type": "TMT", "value_scale": "linear"},
    }
    pd.DataFrame({"Protein": ["P12345", "P12345-2", "P1;P2", "UNKNOWN"],
                  "A1": ["10", "11", "12", ""], "B1": ["100", "101", "102", ""]}).to_csv(
        project.root / "input/processed/data.csv", index=False)
    pd.DataFrame([
        {"source_row": 1, "original_id": "P12345", "uniprot_accession": "P12345",
         "gene_symbol": "GENE1", "gene_name": "Gene one", "protein_name": "Protein one",
         "aliases": "ALPHA;COMMON", "mapping_status": "mapped_unique", "tax_id": "9606"},
        {"source_row": 2, "original_id": "P12345-2", "uniprot_accession": "P12345-2",
         "gene_symbol": "GENE1", "mapping_status": "mapped_unique", "tax_id": "9606"},
        {"source_row": 3, "original_id": "P1;P2", "uniprot_accession": "P1;P2",
         "gene_symbol": "GROUP", "mapping_status": "ambiguous", "tax_id": "9606"},
        {"source_row": 4, "original_id": "UNKNOWN", "mapping_status": "unmapped", "tax_id": "9606"},
        {"source_row": 5, "original_id": "GENE1", "gene_symbol": "GENE1",
         "mapping_status": "mapped_unique", "tax_id": "10090", "organism": "Mus musculus"},
        {"source_row": 6, "original_id": "P7;P8", "original_cell": "P7;P8",
         "uniprot_accession": "P7", "mapping_status": "mapped_unique", "tax_id": "9606"},
        {"source_row": 6, "original_id": "P7;P8", "original_cell": "P7;P8",
         "uniprot_accession": "P8", "mapping_status": "mapped_unique", "tax_id": "9606"},
    ]).to_csv(project.root / "mapping/tables/protein_catalog.csv", index=False)
    project.save()
    return project


def test_exact_partial_identifiers_types_organisms_and_ambiguity(tmp_path):
    service = ProteinExplorerService(project_fixture(tmp_path))
    exact = service.search("P12345")
    assert exact[0].match_type == "Exact" and exact[0].identity.entity_type == "protein"
    assert service.search("P123")[0].match_type == "Partial"
    assert service.search("ALPHA")[0].matched_field == "aliases"
    assert service.search("P12345-2")[0].identity.entity_type == "isoform"
    assert service.search("P1;P2")[0].identity.entity_type == "ambiguous"
    genes = service.search("GENE1")
    assert {hit.identity.tax_id for hit in genes} == {"9606", "10090"}
    assert len(service.search("GENE1", tax_id="9606")) == 2  # protein and isoform remain distinct
    assert service.search("P7")[0].identity.entity_type == "protein_group"


def test_original_values_keep_scale_replicates_and_observation_state(tmp_path):
    service = ProteinExplorerService(project_fixture(tmp_path))
    identity = service.search("P12345")[0].identity
    values = service.original_values(identity)
    assert set(values.scale) == {"log2", "linear"}
    assert set(values.quantification_method) == {"LFQ", "TMT"}
    assert values.imputed.eq(False).all()
    assert values.query("quantification_method == 'LFQ'").biological_replicate.iloc[0] == "1"
    assert values.query("quantification_method == 'TMT'").technical_replicate.iloc[0] == "1"


def test_historical_run_is_explicit_and_preserves_differential_fields(tmp_path, monkeypatch):
    service = ProteinExplorerService(project_fixture(tmp_path))
    identity = service.search("P12345")[0].identity
    assert service.differential(identity, None)["state"] == "Analysis not selected"
    frame = pd.DataFrame({"source_row": ["1"], "uniprot_accession": ["P12345"],
        "logFC": ["-2"], "P.Value": ["0.01"], "adj.P.Val": ["0.04"], "classification": ["Lower in B"]})
    monkeypatch.setattr(module, "load_differential_run", lambda project, run: {
        "tables": {"all_results": frame}, "metadata": {"condition_A": "A", "condition_B": "B",
        "statistical_method": "limma"}})
    result = service.differential(identity, "frozen-1")
    assert result["table"].iloc[0].logFC == "-2"
    assert result["metadata"]["condition_A"] == "A"


def test_export_has_provenance_and_no_recalculation(tmp_path):
    service = ProteinExplorerService(project_fixture(tmp_path))
    identity = service.search("P12345")[0].identity
    destination = service.export(identity, tmp_path / "export")
    provenance = json.loads((destination / "provenance.json").read_text())
    assert provenance["identity"]["key"] == identity.key
    assert provenance["selected_runs"] == {"presence": None, "differential": None, "comparison": None}
    assert "without recalculation" in provenance["note"]


def test_tabs_history_restore_and_project_isolation(app, tmp_path):
    first = project_fixture(tmp_path, "First")
    service = ProteinExplorerService(first)
    protein, isoform = service.search("P12345")[0].identity, service.search("P12345-2")[0].identity
    page = ProteinExplorerPage(); page.set_project(first)
    page.open_identity(protein); page.open_identity(protein); page.open_identity(isoform)
    assert page.cards.count() == 2 and len(page._history) == 3
    restored = ProteinExplorerPage(); restored.set_project(open_project(first.root))
    assert restored.cards.count() == 2
    second = create_project(tmp_path, "Second")
    page.set_project(second)
    isolated = ProteinExplorerPage(); isolated.set_project(open_project(second.root))
    assert isolated.cards.count() == 0 and isolated._history == []


def test_old_project_without_mapping_is_compatible(tmp_path):
    project = create_project(tmp_path, "Old")
    assert ProteinExplorerService(project).search("anything") == []


def test_external_entity_from_existing_local_index_is_traceable(tmp_path):
    project = create_project(tmp_path, "External")
    project.config["organism_tax_id"] = "9606"; project.save()
    index = tmp_path / "annotation.sqlite"
    with sqlite3.connect(index) as connection:
        connection.execute("CREATE TABLE annotation_cache(source TEXT, query_id TEXT, query_type TEXT, tax_id TEXT, payload TEXT, retrieved_at TEXT)")
        connection.execute("INSERT INTO annotation_cache VALUES(?,?,?,?,?,?)",
                           ("uniprot", "Q99999", "uniprot", "9606", "{}", "2026-01-01"))
    hit = ProteinExplorerService(project, index).search("Q99999")[0]
    assert hit.identity.dataset == "External entity"
    assert hit.experimental_data is False
    assert hit.identity.mapping_source == "Local uniprot identification cache"
