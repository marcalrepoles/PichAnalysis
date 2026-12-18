import json
import os
import shutil
from pathlib import Path

import pandas as pd
import pytest

from pichanalysis.core.project import create_project
from pichanalysis.core.experiment_comparison import (ComparisonError, ComparisonSpec,
    TableSpec, compare, load_run, sha256)
from pichanalysis.core import functional_comparison as functional


def projects(tmp_path):
    destination = create_project(tmp_path / "destination", "Current")
    a = create_project(tmp_path / "source_a", "Same name")
    b = create_project(tmp_path / "source_b", "Same name")
    for source in (a, b):
        source.config["organism_tax_id"] = 9606
        source.config["organism_name"] = "Homo sapiens"
        source.config["experiment"] = {"id": "same-internal-id", "name": "Same experiment"}
        source.save()
    return destination, a, b


def table(source, ids):
    path = source.root / "input/processed/table.csv"
    pd.DataFrame({"id": ids}).to_csv(path, index=False)
    return path


def file_hashes(root):
    return {str(path.relative_to(root)): sha256(path) for path in root.rglob("*") if path.is_file()}


def test_independent_projects_same_names_and_ids_are_frozen(tmp_path):
    destination, a, b = projects(tmp_path)
    left, right = table(a, ["P12345", "Q11111"]), table(b, ["P12345", "B22222"])
    before = (file_hashes(a.root), file_hashes(b.root))
    spec = ComparisonSpec(TableSpec(str(left), "id", "uniprot", source_kind="project",
        source_project=str(a.root)), TableSpec(str(right), "id", "uniprot",
        source_kind="project", source_project=str(b.root)), "uniprot")
    root = compare(destination, spec, run_id="cross")
    assert (file_hashes(a.root), file_hashes(b.root)) == before
    loaded = load_run(destination, root.name)
    assert loaded["tables"]["shared"].comparison_entity.tolist() == ["P12345"]
    identities = loaded["manifest"]["source_projects"]
    assert identities["A"]["project_name"] == identities["B"]["project_name"]
    assert identities["A"]["source_root"] != identities["B"]["source_root"]
    assert identities["A"]["project_sha256"] and identities["B"]["project_sha256"]
    from pichanalysis.core.derived_set_handoff import prepare
    catalog = destination.root / "mapping/tables/protein_catalog.csv"
    pd.DataFrame({"uniprot_accession": ["P12345"], "source_row": [1]}).to_csv(catalog, index=False)
    assert prepare(destination, "cross", "shared", "go")["source_rows"] == [1]
    shutil.rmtree(a.root); shutil.rmtree(b.root)
    assert load_run(destination, "cross")["tables"]["shared"].comparison_entity.tolist() == ["P12345"]


def test_same_inputs_have_equivalent_scientific_results(tmp_path):
    destination, a, b = projects(tmp_path)
    left, right = table(a, ["P12345", "Q11111"]), table(b, ["P12345", "Q11111"])
    cross = ComparisonSpec(TableSpec(str(left), "id", "uniprot", source_kind="project",
        source_project=str(a.root)), TableSpec(str(right), "id", "uniprot",
        source_kind="project", source_project=str(b.root)), "uniprot")
    local = ComparisonSpec(TableSpec(str(left), "id", "uniprot"),
        TableSpec(str(right), "id", "uniprot"), "uniprot")
    first = load_run(destination, compare(destination, cross, run_id="cross").name)
    second = load_run(destination, compare(destination, local, run_id="local").name)
    pd.testing.assert_frame_equal(first["tables"]["master_comparison"],
        second["tables"]["master_comparison"])


def test_cross_organism_and_invalid_sources_are_rejected(tmp_path):
    destination, a, b = projects(tmp_path)
    left, right = table(a, ["P12345"]), table(b, ["P12345"])
    spec = ComparisonSpec(TableSpec(str(left), "id", "uniprot", source_kind="project",
        source_project=str(a.root)), TableSpec(str(right), "id", "uniprot",
        source_kind="project", source_project=str(b.root)), "uniprot")
    b.config["organism_tax_id"] = 10090; b.save()
    with pytest.raises(ComparisonError, match="organisms differ"):
        compare(destination, spec)
    b.config["organism_tax_id"] = None; b.save()
    with pytest.raises(ComparisonError, match="Confirm matching organism tax IDs"):
        compare(destination, spec)
    b.config["organism_tax_id"] = 9606; b.save()
    (b.root / "project.json").write_text("corrupt", encoding="utf-8")
    with pytest.raises(ComparisonError, match="unavailable or invalid"):
        compare(destination, spec)


def test_functional_runs_with_same_id_from_two_projects(tmp_path, monkeypatch):
    destination, a, b = projects(tmp_path)
    left, right = table(a, ["P12345"]), table(b, ["P12345"])
    spec = ComparisonSpec(TableSpec(str(left), "id", "uniprot", source_kind="project",
        source_project=str(a.root)), TableSpec(str(right), "id", "uniprot",
        source_kind="project", source_project=str(b.root)), "uniprot")
    compare(destination, spec, run_id="base")
    before = (file_hashes(a.root), file_hashes(b.root))
    def source(project, module, run_id):
        assert module == "kegg" and run_id == "same-run"
        label = "A" if Path(project.root) == a.root else "B"
        frame = pd.DataFrame({"pathway_id": ["hsa00010"], "pathway_name": [label],
            "gene_count": [1], "genes": ["P12345"]})
        return {"snapshot_id": f"snapshot-{label}", "minimum_overlap": 1}, {
            "Pathways": {"frequency": frame}}
    monkeypatch.setattr(functional, "_source", source)
    run = functional.compare(destination, functional.FunctionalSpec("base", "kegg",
        "same-run", "same-run", str(a.root), str(b.root)))
    assert (file_hashes(a.root), file_hashes(b.root)) == before
    loaded = functional.load_functional(destination, "base", "kegg", run.name)
    assert loaded["tables"]["Pathways"]["master"].iloc[0].name_A == "A"
    assert loaded["tables"]["Pathways"]["master"].iloc[0].name_B == "B"
    shutil.rmtree(a.root); shutil.rmtree(b.root)
    assert functional.load_functional(destination, "base", "kegg", run.name)["tables"]["Pathways"]["master"].iloc[0].name_B == "B"
    frozen = run / "inputs/source_b/pathways/frequency.csv"
    frozen.write_text("tampered\n", encoding="utf-8")
    with pytest.raises(functional.FunctionalComparisonError, match="integrity"):
        functional.load_functional(destination, "base", "kegg", run.name)


def test_cross_project_presence_and_reversed_differential(tmp_path, monkeypatch):
    destination, a, b = projects(tmp_path)
    for source, conditions, up in ((a, ("Control", "Drug"), True),
                                   (b, ("Induced", "Baseline"), False)):
        root = source.root / "analyses/presence_absence/runs/same-run"
        (root / "tables").mkdir(parents=True)
        (root / "metadata.json").write_text(json.dumps({"conditions": list(conditions),
            "rule_mode": "count", "rule_value": 1, "threshold": 0}), encoding="utf-8")
        pd.DataFrame({"source_row": [1], "original_id": ["P12345"]}).to_csv(
            root / "tables/classification.csv", index=False)
        pd.DataFrame({"source_row": [1, 1], "condition": list(conditions),
            "n_detected": [1, 0] if up else [0, 1],
            "n_total_replicates": [2, 3], "detection_fraction": [0.5, 0] if up else [0, 1/3],
            "reproducible": [up, not up]}).to_csv(root / "tables/condition_detection.csv", index=False)
    def differential(source, run_id):
        assert run_id == "same-run"
        is_a = Path(source.root) == a.root
        return {"tables": {"all_results": pd.DataFrame({
            "uniprot_accession": ["P12345"], "tested": [True],
            "combined_significant": [True], "effect_direction": [
                "higher_in_condition_A" if is_a else "higher_in_condition_B"],
            "effect": [2 if is_a else -2], "P.Value": [0.01], "adj.P.Val": [0.02],
            "n_A_model": [2], "n_B_model": [3]}),
            "qualitative_candidates": pd.DataFrame()},
            "metadata": {"organism_tax_id": 9606, "statistical_method": "limma" if is_a else "deqms",
                "significance_metric": "fdr", "prepared_scale": "log2",
                "quantification_type": "lfq_intensity"}}
    monkeypatch.setattr("pichanalysis.core.differential_analysis.load_run", differential)
    def source_spec(source):
        return TableSpec(str(source.root / "analyses/presence_absence/runs/same-run/tables/classification.csv"),
            "original_id", "uniprot", source_kind="presence:same-run",
            source_project=str(source.root))
    spec = ComparisonSpec(source_spec(a), source_spec(b), "uniprot",
        differential_a="same-run", differential_b="same-run", comparable_contrasts=True,
        differential_match_a=True, differential_match_b=True,
        contrast_orientation_b="reversed", contrast_orientation_confirmed=True,
        presence_a="same-run", presence_b="same-run", condition_a_first="Control",
        condition_a_second="Drug", condition_b_first="Induced",
        condition_b_second="Baseline", condition_correspondence_confirmed=True)
    before = (file_hashes(a.root), file_hashes(b.root))
    root = compare(destination, spec, run_id="cross-science")
    assert (file_hashes(a.root), file_hashes(b.root)) == before
    loaded = load_run(destination, root.name)
    assert loaded["tables"]["differential_increased_increased"].comparison_entity.tolist() == ["P12345"]
    assert loaded["tables"]["exclusive_inverted"].comparison_entity.tolist() == ["P12345"]
    assert loaded["manifest"]["differential"]["statistical_method_B"] == "deqms"
    shutil.rmtree(a.root); shutil.rmtree(b.root)
    assert load_run(destination, root.name)["tables"]["differential_increased_increased"].comparison_entity.tolist() == ["P12345"]


def test_missing_or_corrupt_cross_project_run(tmp_path):
    destination, a, b = projects(tmp_path)
    for source in (a, b):
        table(source, ["P12345"])
    spec = ComparisonSpec(TableSpec(str(a.root / "input/processed/table.csv"), "id", "uniprot",
        source_kind="presence:missing", source_project=str(a.root)),
        TableSpec(str(b.root / "input/processed/table.csv"), "id", "uniprot",
            source_kind="presence:missing", source_project=str(b.root)), "uniprot",
        presence_a="missing", presence_b="missing", condition_a_first="A",
        condition_a_second="B", condition_b_first="A", condition_b_second="B",
        condition_correspondence_confirmed=True)
    with pytest.raises(ComparisonError, match="unavailable"):
        compare(destination, spec)


def test_selecting_external_project_keeps_open_project(tmp_path):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    from pichanalysis.ui.experiment_comparison_page import ExperimentComparisonPage
    app = QApplication.instance() or QApplication([])
    destination, a, b = projects(tmp_path)
    page = ExperimentComparisonPage()
    page.set_project(destination)
    page.source_a.set_source_project(a)
    page.source_b.set_source_project(b)
    assert page.project.root == destination.root
    assert page.source_a.project.root == a.root
    assert page.source_b.project.root == b.root
    assert str(destination.root) in page.storage.text()


@pytest.mark.parametrize("module,unit,column,identifier", [
    ("go", "BP", "GO_ID", "GO:0001"),
    ("kegg", "Pathways", "pathway_id", "hsa00010"),
    ("reactome", "Pathways", "Reactome_ID", "R-HSA-1"),
    ("mitocarta", "Membership", "canonical_gene_key", "GENE1"),
    ("mtdna", "Categories", "category", "mtDNA"),
    ("domains", "InterPro", "InterPro_ID", "IPR0001"),
    ("complexes", "Complexes", "complex_id", "CPX-1"),
    ("string", "Nodes", "string_protein_id", "9606.A")])
def test_all_functional_modules_accept_independent_source_projects(
        tmp_path, monkeypatch, module, unit, column, identifier):
    destination, a, b = projects(tmp_path)
    left, right = table(a, ["P12345"]), table(b, ["P12345"])
    compare(destination, ComparisonSpec(TableSpec(str(left), "id", "uniprot",
        source_kind="project", source_project=str(a.root)),
        TableSpec(str(right), "id", "uniprot", source_kind="project",
            source_project=str(b.root)), "uniprot"), run_id="base")
    def source(project, selected_module, run_id):
        assert selected_module == module and run_id == "same"
        label = "A" if Path(project.root) == a.root else "B"
        return {"snapshot_id": f"{module}-{label}", "organism_tax_id": 9606}, {
            unit: {"frequency": pd.DataFrame({column: [identifier], "name": [label],
                "gene_count": [1], "Protein_count": [1], "target_entity_count": [1],
                "target_member_count": [1], "is_mitocarta": [True]})}}
    monkeypatch.setattr(functional, "_source", source)
    result = functional.compare(destination, functional.FunctionalSpec("base", module,
        "same", "same", str(a.root), str(b.root)))
    loaded = functional.load_functional(destination, "base", module, result.name)
    assert loaded["tables"][unit]["master"].iloc[0].entity_id == identifier
    assert loaded["config"]["source_projects"]["A"]["source_root"] != loaded["config"]["source_projects"]["B"]["source_root"]
