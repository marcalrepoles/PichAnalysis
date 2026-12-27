import json
import os
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pandas as pd
import pytest
from PySide6.QtGui import QImage
from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication

from pichanalysis.core.frozen_enrichment_figures import RECIPES, regenerate_enrichment
from pichanalysis.core.go_analysis import read_go_outputs
from pichanalysis.core.pathway_explorer import PathwayRef
from pichanalysis.core.pathway_resources import acquire_pathway_resources, supplemental_paths
from pichanalysis.core.r_runtime import RRuntime
from pichanalysis.ui.frozen_figure_export import regenerate_frequency
from pichanalysis.ui.mitocarta_genes import MitoCartaGenes
from pichanalysis.ui.pathway_explorer_page import PathwayExplorerPage
from pichanalysis.ui import dialog_folders


def test_regeneration_uses_frozen_enrichment_tables(tmp_path):
    root = tmp_path / "project"
    run_root = root / "analyses/KEGG/runs/A"
    tables = run_root / "enrichment"
    tables.mkdir(parents=True)
    original = ("name,p_adjust,target_gene_count,target_gene_total\n"
                "Fixture pathway,1,2,4\n")
    all_results = tables / "kegg_pathway_all.csv"
    all_results.write_text(original, encoding="utf-8")
    (tables / "kegg_pathway_significant.csv").write_text(original.splitlines()[0] + "\n", encoding="utf-8")
    parameters = root / "scripts/runs/A_kegg_analysis"
    parameters.mkdir(parents=True)
    (parameters / "parameters.json").write_text('{"top-n":"1","fdr-cutoff":"0.05"}', encoding="utf-8")
    run = SimpleNamespace(module="kegg", run_id="A", source_path=run_root, snapshot="X",
                          input_lineage="Frozen", metadata={"completion_status": "Partial"})
    runtime = RRuntime()
    if not runtime.available:
        pytest.skip("Rscript unavailable")
    export = regenerate_enrichment(SimpleNamespace(root=root), run, RECIPES["kegg"][0], tmp_path, runtime)
    manifest = json.loads((export / "figure_manifest.json").read_text(encoding="utf-8"))
    assert manifest["status"] == "Complete"
    assert manifest["run_id"] == "A" and manifest["parameters"]["top-n"] == "1"
    assert (export / "enrichment_dot.pdf").read_bytes().startswith(b"%PDF-")
    assert not QImage(str(export / "enrichment_dot.png")).isNull()
    assert all_results.read_text(encoding="utf-8") == original
    assert not (run_root / "graphs").exists()


def test_frequency_pages_are_new_exports(tmp_path):
    app = QApplication.instance() or QApplication([])
    root = tmp_path / "frozen"
    root.mkdir()
    table = root / "frequency.csv"
    table.write_text("term,count\nOne,1\nTwo,2\n", encoding="utf-8")
    run = SimpleNamespace(source_path=root, module="test", label="Test", run_id="A",
                          metadata={}, snapshot="X", input_lineage="Frozen")
    export = regenerate_frequency(run, table, tmp_path, "term", "count", 1)
    assert len(list(export.glob("*.png"))) == 2
    assert all((export/f"frequency-{page:03}.pdf").read_bytes().startswith(b"%PDF-")
               for page in (1,2))
    with pytest.raises(ValueError, match="outside the frozen run"):
        regenerate_frequency(run, table, root, "term", "count")
    assert list(root.iterdir()) == [table]


def test_kegg_acquisition_checks_release_then_stores_verified_kgml(tmp_path):
    snapshot = tmp_path / "snapshot"
    (snapshot / "metadata").mkdir(parents=True)
    (snapshot / "metadata/kegg_info.txt").write_text("Release 1.0+/01-01, Jan 26\n", encoding="utf-8")
    (snapshot / "images").mkdir()
    (snapshot / "images/hsa00010.png").write_bytes(b"existing local image")
    calls = []
    provider = SimpleNamespace(base_url="https://rest.kegg.jp", pathway_routes=lambda _: {"kgml": "get/hsa00010/kgml"})
    release = b"Release 2.0+/02-02, Feb 26"

    def fetch(route):
        calls.append(route)
        return release if route == "info/kegg" else b'<pathway name="path:hsa00010" org="hsa"/>'

    provider.fetch = fetch
    repo = SimpleNamespace(snapshot=snapshot, manager=SimpleNamespace(provider=provider),
                           catalog=lambda:pd.DataFrame({"pathway_id":["hsa00010"]}))
    ref = PathwayRef("KEGG","hsa00010","hsa","9606","snapshot")
    with pytest.raises(ValueError, match="different release"):
        acquire_pathway_resources(repo,ref)
    assert calls == ["info/kegg"]
    release = b"Release 1.0+/01-01, Jan 26"
    acquire_pathway_resources(repo,ref)
    assert set(supplemental_paths(snapshot,"hsa00010")) == {"pathway.xml"}
    before = list(calls)
    acquire_pathway_resources(repo,ref)
    assert calls == before


def test_reactome_acquisition_requests_only_the_pinned_pair(tmp_path):
    snapshot = tmp_path / "reactome"
    snapshot.mkdir()
    urls = []

    def fetch(url):
        urls.append(url)
        return (b'{"stId":"R-HSA-42"}' if url.endswith(".graph.json") else
                b'{"stableId":"R-HSA-42","nodes":[{"id":1}]}')

    repo = SimpleNamespace(snapshot=snapshot, manifest={"release_version":"96"},
                           database=SimpleNamespace(interactive_paths=lambda *_:None),
                           catalog=lambda:pd.DataFrame({"pathway_id":["R-HSA-42"]}))
    ref = PathwayRef("Reactome","R-HSA-42","R-HSA","9606","reactome")
    acquire_pathway_resources(repo,ref,fetch_reactome=fetch)
    assert urls == ["https://reactome.org/download/96/diagram/R-HSA-42.json",
                    "https://reactome.org/download/96/diagram/R-HSA-42.graph.json"]
    assert set(supplemental_paths(snapshot,"R-HSA-42","96")) == {"layout.json","graph.json"}
    assert not supplemental_paths(snapshot,"R-HSA-42","97")


def test_mitocarta_gene_filter_preserves_multiple_documented_locations(tmp_path):
    app = QApplication.instance() or QApplication([])
    raw = tmp_path / "raw" / "A"
    raw.mkdir(parents=True)
    (raw/"target_genes.csv").write_text("canonical_gene_key\nNCBI:1\nNCBI:2\n",encoding="utf-8")
    membership = pd.DataFrame({"canonical_gene_key":["NCBI:1","NCBI:2"],
        "gene_symbol":["A","B"],"ncbi_gene_id":[1,2],"is_mitocarta":[True,True]})
    mapping=membership.assign(uniprot_accession=["P12345-2","Q12345"],protein_name=["Alpha","Beta"])
    outputs=SimpleNamespace(run_root=tmp_path,metadata={"run_id":"A"},membership=membership,mapping=mapping,
        subcompartment_frequency=pd.DataFrame({"Subcompartment":["Matrix","mitochondrial matrix","MIM","Unknown"],"Genes":["A","A","A","B"]}),
        pathway_frequency=pd.DataFrame({"MitoPathway":["P1","P2"],"Genes":["A","B"]}))
    page=MitoCartaGenes()
    page.set_outputs(outputs)
    assert page.table.rowCount()==2
    page.regions[-1][0].click()
    assert page.compartment.currentText()=="Matrix" and page.table.rowCount()==1
    assert "1 of 2 unique MitoCarta genes" in page.counts.text()
    assert "(50.0%)" in page.counts.text()
    page.table.selectRow(0)
    assert page.details.text().startswith("A | MIM, Matrix")
    assert page.regions[-1][0].text().startswith("✓") and page.regions[-2][0].text().startswith("✓")
    assert "Unknown" in page.unplaced.text()
    page.select_compartment("Unknown")
    assert page.table.rowCount()==1 and page.table.item(0,0).text()=="B"
    assert all(item.opacity()==1 for item in page.diagram.regions)
    page.all_proteins.click()
    assert page.table.rowCount()==2


def test_export_folders_are_independent(tmp_path,monkeypatch):
    settings=QSettings(str(tmp_path/"preferences.ini"),QSettings.Format.IniFormat)
    monkeypatch.setattr(dialog_folders,"QSettings",lambda *_:settings)
    graph=tmp_path/"graphs";graph.mkdir()
    table=tmp_path/"tables";table.mkdir()
    values=iter([(str(graph/"a.png"),""),(str(table/"a.csv"),""),("","")])
    calls=[]

    def choose(_parent,_title,initial,_filters):
        calls.append(initial)
        return next(values)

    monkeypatch.setattr(dialog_folders.QFileDialog,"getSaveFileName",choose)
    dialog_folders.remembered_save(None,"graph_export","Export graph","a.png")
    dialog_folders.remembered_save(None,"table_export","Export table","a.csv")
    dialog_folders.remembered_save(None,"graph_export","Export graph","b.png")
    assert calls[-1]==str(graph/"b.png")
    assert settings.value("folders/table_export")==str(table)


def test_go_reader_selects_frozen_history_without_using_latest(tmp_path):
    analysis=tmp_path/"analyses/GO"
    run=analysis/"runs/older"
    (run/"annotation").mkdir(parents=True)
    (analysis/"latest_metadata.json").write_text('{"run_id":"newer"}',encoding="utf-8")
    (run/"metadata.json").write_text('{"run_id":"older"}',encoding="utf-8")
    (run/"annotation/go_annotations.csv").write_text("GO_ID\nGO:0000001\n",encoding="utf-8")
    (run/"annotation/unannotated_proteins.csv").write_text("source_row\n",encoding="utf-8")
    (run/"summary.csv").write_text("ontology,terms_tested\nBP,1\n",encoding="utf-8")
    output=read_go_outputs(SimpleNamespace(root=tmp_path),"older")
    assert output.metadata["run_id"]=="older"
    assert output.annotations.GO_ID.tolist()==["GO:0000001"]


def test_pathway_search_row_keeps_taxonomy_and_snapshot(tmp_path,monkeypatch):
    app=QApplication.instance() or QApplication([])
    page=PathwayExplorerPage(SimpleNamespace())
    page.project=SimpleNamespace(root=tmp_path)
    page.repositories={"KEGG":SimpleNamespace(state="Ready",search=lambda *_args,**_kwargs:
        pd.DataFrame([{"pathway_id":"hsa00010","name":"Test pathway","organism_code":"hsa",
                       "tax_id":"9606","source":"KEGG","snapshot_id":"frozen"}]))}
    opened=[]
    monkeypatch.setattr(page,"open_reference",opened.append)
    page.search()
    page.results.selectRow(0)
    page._open_selected()
    assert opened==[PathwayRef("KEGG","hsa00010","hsa","9606","frozen",str(tmp_path))]
