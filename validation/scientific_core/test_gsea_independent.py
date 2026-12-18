"""Controlled ranking checks and an independent direct-fgsea reference."""
import os
import shutil
import subprocess
from pathlib import Path
import json
from types import SimpleNamespace

import pandas as pd
import pytest

from pichanalysis.core.gsea_analysis import (GSEAParameters, build_ranking, collection_tables,
                                              compare_runs, load_run, plot_comparison, run)


ROOT = Path(__file__).resolve().parents[2]


def inputs():
    features = pd.DataFrame({"feature_id": list("ABCDEFGH"),
                             "source_row": [str(i) for i in range(1, 9)],
                             "original_identifier": list("ABCDEFGH")})
    catalog = pd.DataFrame({"source_row": features.source_row,
                            "ncbi_gene_id": ["1", "2", "2", "3", "4", "5;6", "7", "8"]})
    results = pd.DataFrame({"feature_id": features.feature_id,
                            "source_row": features.source_row,
                            "original_identifier": features.original_identifier,
                            "tested": ["TRUE"] * 7 + ["FALSE"],
                            "effect": ["1", "-1", "1", "0", "2", "1", "1", "1"],
                            "log2FC": ["1", "-1", "1", "0", "2", "1", "1", "1"],
                            "limma_t": ["2", "-3", "3", "0", "inf", "2", "1", "1"],
                            "limma_P.Value": ["0.1"] * 8})
    return results, features, catalog


def test_ranking_strategies_and_exclusions():
    results, features, catalog = inputs()
    unique, mapping, excluded, summary = build_ranking(results, features, catalog,
        method="limma", metric="method_t", strategy="unique")
    assert unique.gene_id.tolist() == ["1", "7", "3"]
    assert summary["genes_with_multiple_entities"] == 1
    assert set(excluded.reason) == {"multiple_eligible_features", "nonfinite_statistic",
                                    "ambiguous_gene_mapping", "not_tested"}
    maximum, _, excluded, _ = build_ranking(results, features, catalog,
        method="limma", metric="method_t", strategy="maximum_absolute")
    assert "2" not in set(maximum.gene_id)
    assert "opposite_sign_maximum_tie" in set(excluded.reason)
    median, _, _, _ = build_ranking(results, features, catalog,
        method="limma", metric="method_t", strategy="median")
    assert median.set_index("gene_id").loc["2", "statistic"] == 0


def test_signed_p_zero_and_deqms_metric():
    results, features, catalog = inputs()
    results["deqms_t"] = results.limma_t
    results["deqms_P.Value"] = results["limma_P.Value"]
    results.loc[0, "deqms_P.Value"] = "0"
    results.loc[6, "effect"] = "inf"
    rank, _, excluded, _ = build_ranking(results, features, catalog,
        method="deqms", metric="signed_log10_p", strategy="unique")
    assert "invalid_method_p_value" in set(excluded.reason)
    assert "nonfinite_effect" in set(excluded.reason)
    assert rank.set_index("gene_id").loc["3", "statistic"] == 0


def test_local_collection_memberships_use_stable_genes(tmp_path):
    go = tmp_path / "go"; kegg = tmp_path / "kegg"; reactome = tmp_path / "reactome"; mito = tmp_path / "mito"
    for folder in (go / "tables", kegg / "tables", reactome / "raw", mito / "tables"):
        folder.mkdir(parents=True)
    pd.DataFrame({"go_id": ["GO:1"], "name": ["Process"]}).to_csv(go / "tables/go_terms.csv", index=False)
    pd.DataFrame({"go_id": ["GO:1", "GO:1"], "db_object_id": ["P1", "P2"],
        "qualifier": ["", "NOT"], "evidence_code": ["EXP", "IEA"], "aspect": ["P", "P"]}).to_csv(
            go / "tables/go_annotations.csv", index=False)
    for filename, content in {"pathway_to_gene.tsv": "pathway_id\tgene_id\nhsa00010\t1\n",
                              "kegg_to_ncbi_geneid.tsv": "kegg_gene_id\tncbi_gene_id\n1\t11\n",
                              "pathways.tsv": "pathway_id\tname\torganism_code\nhsa00010\tPath\thsa\n"}.items():
        (kegg / "tables" / filename).write_text(content)
    (reactome / "raw/ReactomePathways.txt").write_text("R-HSA-1\tReactome Path\tHomo sapiens\n")
    (reactome / "raw/NCBI2Reactome.txt").write_text("11\tR-HSA-1\n")
    pd.DataFrame({"mitopathway": ["M1"], "gene_symbol": ["GENE1"]}).to_csv(
        mito / "tables/mitopathway_membership.csv", index=False)
    pd.DataFrame({"gene_symbol": ["GENE1"], "ncbi_gene_id": ["11"]}).to_csv(
        mito / "tables/mitocarta_genes.csv", index=False)
    manager = SimpleNamespace(gene_ontology=SimpleNamespace(active_snapshot=lambda: go),
        active_snapshot=lambda: kegg, reactome=SimpleNamespace(active_snapshot=lambda: reactome),
        mitocarta=SimpleNamespace(active_snapshot=lambda: mito))
    catalog = pd.DataFrame({"source_row": ["1", "2"], "uniprot_accession": ["P1", "P2"],
                            "ncbi_gene_id": ["11", "12"]})
    frames, sources = collection_tables(manager, ("GO_BP", "KEGG", "Reactome", "MitoPathways"),
                                         catalog, ("EXP",))
    memberships = pd.concat(frames, ignore_index=True)
    assert set(memberships.gene_id) == {"11"}
    assert set(memberships.collection) == {"GO_BP", "KEGG", "Reactome", "MitoPathways"}
    assert len(sources) == 4


def test_official_fgsea_against_independent_script(tmp_path):
    rscript = shutil.which("Rscript") or Path("C:/Program Files/R/R-4.6.0/bin/Rscript.exe")
    if not Path(rscript).is_file():
        pytest.skip("Rscript unavailable")
    environment = dict(os.environ)
    environment.setdefault("R_LIBS_USER", str(Path.home() / "AppData/Local/R/win-library/4.6"))
    check = subprocess.run([str(rscript), "-e", "quit(status=if(requireNamespace('fgsea',quietly=TRUE)) 0 else 1)"],
                           env=environment, capture_output=True)
    if check.returncode:
        pytest.skip("fgsea unavailable in the configured R library")
    ranking = pd.DataFrame({"gene_id": [str(i) for i in range(1, 21)],
                            "statistic": [float(11-i) for i in range(1, 21)],
                            "feature_ids": [f"F{i}" for i in range(1, 21)]})
    sets = pd.DataFrame([{"collection": "Controlled", "set_id": group,
                          "set_name": group, "gene_id": str(gene)}
                         for group, genes in (("top", range(1, 6)), ("bottom", range(16, 21)),
                                              ("mixed", (2, 6, 10, 14, 18))) for gene in genes])
    rank_file, set_file = tmp_path / "rank.csv", tmp_path / "sets.csv"
    ranking.to_csv(rank_file, index=False); sets.to_csv(set_file, index=False)
    actual, reference = tmp_path / "actual.csv", tmp_path / "reference.csv"
    for script, output, args in ((ROOT / "r_scripts/14_gsea.R", actual,
                                  ["3", "20", "1", "12345"]),
                                 (ROOT / "validation/scientific_core/gsea_reference.R", reference, [])):
        subprocess.run([str(rscript), str(script), str(rank_file), str(set_file), str(output), *args],
                       env=environment, check=True, capture_output=True)
    left = pd.read_csv(actual).set_index("pathway").sort_index()
    right = pd.read_csv(reference).set_index("pathway").sort_index()
    assert left.index.tolist() == right.index.tolist()
    for column in ("ES", "NES", "pval", "padj", "log2err"):
        pd.testing.assert_series_equal(left[column], right[column], check_names=False, rtol=1e-10, atol=1e-12)
    assert left.leadingEdge.tolist() == right.leadingEdge.tolist()
    assert left.loc["top", "NES"] > 0 and left.loc["bottom", "NES"] < 0
    plot_prefix = tmp_path / "curve"
    subprocess.run([str(rscript), str(ROOT / "r_scripts/15_gsea_plot.R"), str(rank_file),
                    str(set_file), "Controlled", "top", str(plot_prefix)],
                   env=environment, check=True, capture_output=True)
    assert plot_prefix.with_suffix(".png").is_file()
    assert plot_prefix.with_suffix(".csv").is_file()
    summary = pd.read_csv(actual).rename(columns={"size": "effective_size", "padj": "fdr"})
    summary = summary.merge(sets[["set_id", "set_name"]].drop_duplicates(),
                            left_on="pathway", right_on="set_id")
    summary.to_csv(tmp_path / "summary.csv", index=False)
    subprocess.run([str(rscript), str(ROOT / "r_scripts/15_gsea_summary.R"),
                    str(tmp_path / "summary.csv"), str(tmp_path / "plots")],
                   env=environment, check=True, capture_output=True)
    assert (tmp_path / "plots/nes_bar.pdf").is_file()
    assert (tmp_path / "plots/dot_plot.svg").is_file()


def test_cross_project_comparison_freezes_sources(tmp_path, monkeypatch):
    from pichanalysis.core import experiment_comparison
    left = SimpleNamespace(root=tmp_path / "left", config={"organism_tax_id": "9606"})
    right = SimpleNamespace(root=tmp_path / "right", config={"organism_tax_id": "9606"})
    for project, side in ((left, "A"), (right, "B")):
        root = project.root / "analyses/GSEA/runs/run"
        root.mkdir(parents=True)
        (root / "metadata.json").write_text(json.dumps({"differential_metadata": {"organism_tax_id": "9606"},
            "metric": "method_t", "strategy": "unique", "artifact_hashes": {}}))
        for name in ("ranking", "mapping", "excluded", "gene_sets"):
            pd.DataFrame({"gene_id": ["1"]}).to_csv(root / f"{name}.csv", index=False)
        pd.DataFrame({"collection": ["GO_BP"], "set_id": ["GO:1"], "set_name": ["Test"],
            "status": ["significant_positive" if side == "A" else "significant_negative"],
            "ES": [0.5], "NES": [1.5], "p_value": [.01], "fdr": [.02],
            "leading_edge_genes": ["1;2" if side == "A" else "2;3"],
            "effective_size": [3]}).to_csv(root / "results.csv", index=False)
    monkeypatch.setattr(experiment_comparison, "source_project",
                        lambda current, path: right if path == "external" else current)
    original = {p.name: p.read_bytes() for p in (right.root / "analyses/GSEA/runs/run").iterdir()}
    output = compare_runs(left, None, "run", "external", "run",
        biological_correspondence_confirmed=True, contrast_orientation_confirmed=True)
    result = pd.read_csv(output / "comparison.csv")
    assert result.loc[0, "comparison_class"] == "significant_opposite"
    assert result.loc[0, "leading_edge_shared"] == 2
    reversed_output = compare_runs(left, None, "run", "external", "run",
        biological_correspondence_confirmed=True, contrast_orientation_confirmed=True, reverse_b=True)
    reversed_result = pd.read_csv(reversed_output / "comparison.csv")
    assert reversed_result.loc[0, "comparison_class"] == "significant_concordant"
    rscript = shutil.which("Rscript") or Path("C:/Program Files/R/R-4.6.0/bin/Rscript.exe")
    if Path(rscript).is_file():
        environment = dict(os.environ)
        environment.setdefault("R_LIBS_USER", str(Path.home() / "AppData/Local/R/win-library/4.6"))
        if subprocess.run([str(rscript), "-e", "quit(status=if(requireNamespace('ggplot2',quietly=TRUE)) 0 else 1)"],
                          env=environment, capture_output=True).returncode == 0:
            class Runtime:
                def run(self, script, *arguments, timeout):
                    return subprocess.run([str(rscript), str(script), *arguments], env=environment,
                                          capture_output=True, text=True)
            plot = plot_comparison(output, Runtime(), tmp_path / "nes_comparison")
            assert plot["svg"].is_file() and plot["csv"].is_file()
    assert original == {p.name: p.read_bytes() for p in (right.root / "analyses/GSEA/runs/run").iterdir()}
    shutil.rmtree(right.root)
    assert (output / "source_B/results.csv").is_file()


def test_full_run_freezes_inputs(tmp_path, monkeypatch):
    from pichanalysis.core import gsea_analysis
    rscript = shutil.which("Rscript") or Path("C:/Program Files/R/R-4.6.0/bin/Rscript.exe")
    environment = dict(os.environ)
    environment.setdefault("R_LIBS_USER", str(Path.home() / "AppData/Local/R/win-library/4.6"))
    if not Path(rscript).is_file() or subprocess.run([str(rscript), "-e",
            "quit(status=if(requireNamespace('fgsea',quietly=TRUE)) 0 else 1)"],
            env=environment, capture_output=True).returncode:
        pytest.skip("fgsea unavailable")
    project = SimpleNamespace(root=tmp_path / "project")
    source = project.root / "source"
    (source / "input").mkdir(parents=True)
    (source / "results").mkdir()
    (source / "input/parameters.json").write_text("{}")
    features = pd.DataFrame({"feature_id": [f"F{i}" for i in range(1, 21)],
        "source_row": [str(i) for i in range(1, 21)],
        "original_identifier": [f"P{i}" for i in range(1, 21)]})
    features.to_csv(source / "input/feature_metadata.csv", index=False)
    catalog = pd.DataFrame({"source_row": features.source_row,
        "original_id": features.original_identifier,
        "ncbi_gene_id": [str(i) for i in range(1, 21)]})
    (project.root / "mapping/tables").mkdir(parents=True)
    catalog.to_csv(project.root / "mapping/tables/protein_catalog.csv", index=False)
    results = pd.DataFrame({"feature_id": features.feature_id, "tested": ["TRUE"] * 20,
        "effect": [str(11-i) for i in range(1, 21)],
        "log2FC": [str(11-i) for i in range(1, 21)],
        "limma_t": [str(11-i) for i in range(1, 21)],
        "limma_P.Value": ["0.5"] * 20})
    results.to_csv(source / "results/differential_results_all.csv", index=False)
    differential = {"metadata": {"organism_tax_id": "9606", "statistical_method": "limma",
        "condition_A": "A", "condition_B": "B"}, "run_root": source,
        "tables": {"all_results": results}}
    monkeypatch.setattr(gsea_analysis, "load_differential", lambda *_: differential)
    members = pd.DataFrame([{"collection": "GO_BP", "set_id": name,
        "set_name": name, "gene_id": str(gene)} for name, genes in
        (("top", range(1, 6)), ("bottom", range(16, 21)),
         ("mixed", (2, 6, 10, 14, 18))) for gene in genes])
    monkeypatch.setattr(gsea_analysis, "collection_tables",
                        lambda *_: ([members], {"GO_BP": []}))
    class Runtime:
        def run(self, script, *arguments, timeout):
            process = subprocess.run([str(rscript), str(script), *arguments], env=environment,
                                     capture_output=True, text=True)
            return process
    output = run(project, object(), Runtime(), "controlled", GSEAParameters(
        "differential", collections=("GO_BP",), min_size=3, max_size=20))
    observed = output["tables"]["results"].set_index("set_id")
    assert set(observed.index) == {"top", "bottom", "mixed"}
    assert float(observed.loc["top", "NES"]) > 0
    assert float(observed.loc["bottom", "NES"]) < 0
    shutil.rmtree(source)
    assert load_run(project, "controlled")["metadata"]["metric"] == "method_t"
