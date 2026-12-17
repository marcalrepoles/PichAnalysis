from types import SimpleNamespace
import json

import pandas as pd
import pytest

from pichanalysis.core.experiment_comparison import (ComparisonError, ComparisonSpec, TableSpec,
    compare, compare_differential, compare_presence, load_run)


@pytest.mark.parametrize("first,second", [
    (a, b) for a in ("Significantly increased", "Not significant", "Significantly decreased")
    for b in ("Significantly increased", "Not significant", "Significantly decreased")])
def test_nine_differential_states(first, second):
    def row(state):
        return {"uniprot_accession": "P12345", "tested": "true",
            "combined_significant": str(state != "Not significant"),
            "effect_direction": "higher_in_condition_B" if state.endswith("decreased")
                else "higher_in_condition_A", "P.Value": 0.01,
            "adj.P.Val": 0.02, "statistical_method": "deqms",
            "significance_metric": "nominal_p", "n_A_model": 2, "n_B_model": 4}
    result, _ = compare_differential(pd.DataFrame([row(first)]), pd.DataFrame([row(second)]),
        {"P12345"}, True)
    record = result.iloc[0]
    assert (record.A_state, record.B_state) == (first, second)
    assert record.A_statistical_method == "deqms"
    assert record.B_significance_metric == "nominal_p"
    assert record.A_n_A_model == 2 and record.B_n_B_model == 4


def test_untested_and_reversed_orientation_stay_distinct():
    frame = pd.DataFrame([{"uniprot_accession": "P12345", "tested": "true",
        "combined_significant": "true", "effect_direction": "higher_in_condition_A"}])
    untested = frame.assign(tested="false")
    result, _ = compare_differential(frame, untested, {"P12345"}, True)
    assert result.iloc[0].comparison_class == "Not tested"
    reversed_result, _ = compare_differential(frame, frame, {"P12345"}, True,
        orientation_b="reversed")
    assert reversed_result.iloc[0].B_state == "Significantly decreased"
    assert reversed_result.iloc[0].comparison_class == "Significant opposite direction"


def test_presence_transitions_and_unequal_replicates():
    def detection(condition_a, condition_b, total):
        return pd.DataFrame([
            {"source_row": 1, "condition": condition_a, "n_detected": total,
             "n_total_replicates": total, "detection_fraction": 1,
             "reproducible": True},
            {"source_row": 1, "condition": condition_b, "n_detected": 0,
             "n_total_replicates": total, "detection_fraction": 0,
             "reproducible": False}])
    entity = {"P12345": {"rows": {1}, "basis": {"exact identifier"}}}
    first = detection("Control", "Treatment", 2)
    maintained = compare_presence(first, detection("Baseline", "Drug", 5), entity, entity,
        ("Control", "Treatment", "Baseline", "Drug"))
    assert maintained.iloc[0].transition == "Exclusive maintained"
    assert maintained.iloc[0].B_condition_1_total == 5
    inverted = compare_presence(first, detection("Drug", "Baseline", 5), entity, entity,
        ("Control", "Treatment", "Baseline", "Drug"))
    assert inverted.iloc[0].transition == "Exclusive inverted"
    absent = compare_presence(first, detection("Baseline", "Drug", 5), entity, {},
        ("Control", "Treatment", "Baseline", "Drug"))
    assert absent.iloc[0].B_detection_state == "Identifier absent from table"
    group = {"P12345": {"rows": {1}, "basis": {"group membership"}}}
    ambiguous = compare_presence(first, first, group, entity,
        ("Control", "Treatment", "Control", "Treatment"))
    assert ambiguous.iloc[0].A_detection_state == "Ambiguous identity"


def test_original_comparison_history_remains_reproducible(tmp_path):
    paths = []
    for name, values in (("a.csv", ["P12345", "Q11111"]),
                         ("b.csv", ["P12345", "B22222"])):
        path = tmp_path / name
        pd.DataFrame({"id": values}).to_csv(path, index=False)
        paths.append(path)
    project = SimpleNamespace(root=tmp_path)
    spec = ComparisonSpec(TableSpec(str(paths[0]), "id", "uniprot"),
        TableSpec(str(paths[1]), "id", "uniprot"), "uniprot")
    compare(project, spec, run_id="frozen")
    paths[0].unlink()
    assert load_run(project, "frozen")["tables"]["shared"].comparison_entity.tolist() == ["P12345"]


def test_frozen_presence_and_differential_outputs_are_exported(tmp_path, monkeypatch):
    project = SimpleNamespace(root=tmp_path)
    presence_root = tmp_path / "analyses/presence_absence/runs"
    for run_id, first, second, count in (("pa", "Control", "Drug", 2),
                                         ("pb", "Baseline", "Induced", 4)):
        root = presence_root / run_id
        (root / "tables").mkdir(parents=True)
        (root / "metadata.json").write_text(json.dumps({"conditions": [first, second],
            "rule_mode": "fraction", "rule_value": 0.5, "threshold": 0,
            "zero_is_missing": True}), encoding="utf-8")
        pd.DataFrame({"original_id": ["P12345"], "classification": [f"{first}-specific"]}).to_csv(
            root / "tables/classification.csv", index=False)
        pd.DataFrame({"source_row": [1, 1], "condition": [first, second],
            "n_detected": [count, 0], "n_total_replicates": [count, count],
            "detection_fraction": [1, 0], "reproducible": [True, False]}).to_csv(
            root / "tables/condition_detection.csv", index=False)
    def differential(run_id):
        return {"tables": {"all_results": pd.DataFrame([{
            "uniprot_accession": "P12345", "tested": True, "combined_significant": True,
            "effect_direction": "higher_in_condition_A", "effect": 2,
            "P.Value": 0.001, "adj.P.Val": 0.01, "n_A_model": 2, "n_B_model": 4}]),
            "qualitative_candidates": pd.DataFrame()},
            "metadata": {"condition_A": "C", "condition_B": "T", "prepared_scale": "log2",
                "quantification_type": "lfq_intensity",
                "statistical_method": "limma" if run_id == "da" else "deqms",
                "significance_metric": "fdr" if run_id == "da" else "nominal_p"}}
    monkeypatch.setattr("pichanalysis.core.differential_analysis.load_run",
        lambda _project, run_id: differential(run_id))
    spec = ComparisonSpec(TableSpec(str(presence_root / "pa/tables/classification.csv"),
        "original_id", "uniprot", source_kind="presence:pa"),
        TableSpec(str(presence_root / "pb/tables/classification.csv"),
            "original_id", "uniprot", source_kind="presence:pb"),
        "uniprot", differential_a="da", differential_b="db",
        comparable_contrasts=True, differential_match_a=True, differential_match_b=True,
        presence_a="pa", presence_b="pb", condition_a_first="Control",
        condition_a_second="Drug", condition_b_first="Baseline",
        condition_b_second="Induced", condition_correspondence_confirmed=True,
        contrast_orientation_confirmed=True)
    root = compare(project, spec, run_id="combined")
    loaded = load_run(project, root.name)
    assert loaded["tables"]["exclusive_maintained"].comparison_entity.tolist() == ["P12345"]
    assert loaded["tables"]["detection_first_first"].comparison_entity.tolist() == ["P12345"]
    assert loaded["tables"]["differential_increased_increased"].comparison_entity.tolist() == ["P12345"]
    assert loaded["tables"]["differential_comparison"].iloc[0].B_statistical_method == "deqms"
    assert loaded["manifest"]["differential"]["method_comparison_warning"]
    assert len(loaded["tables"]["master_comparison"]) == 1
    assert (root / "tables/behavior_matrix.csv").is_file()
    assert (root / "tables/effect_scatter_data.csv").is_file()
    assert (root / "graphs/overlap.png").is_file()
    assert (root / "graphs/behavior_matrix.png").is_file()
    assert (root / "experiment_comparison.xlsx").is_file()
    from pichanalysis.core.derived_set_handoff import DESTINATIONS, prepare
    catalog = tmp_path / "mapping/tables/protein_catalog.csv"
    catalog.parent.mkdir(parents=True)
    pd.DataFrame({"uniprot_accession": ["P12345"], "source_row": [1]}).to_csv(catalog, index=False)
    for destination in DESTINATIONS:
        handoff = prepare(project, "combined", "differential_increased_increased", destination)
        assert handoff["source_rows"] == [1]
        assert prepare(project, "combined", "detection_first_first", destination)["source_rows"] == [1]
    assert (root / "comparison_config.json").is_file()
    assert root == tmp_path / "analyses/experiment_comparison/runs/combined"
    for source in (presence_root / "pa", presence_root / "pb"):
        (source / "tables/condition_detection.csv").unlink()
    assert root.exists(), str(root)
    assert (root / "comparison_config.json").is_file()
    assert load_run(project, "combined")["tables"]["exclusive_maintained"].comparison_entity.tolist() == ["P12345"]
    (root / "tables/exclusive_maintained.csv").write_text("tampered\n", encoding="utf-8")
    with pytest.raises(ComparisonError, match="integrity"):
        load_run(project, "combined")
