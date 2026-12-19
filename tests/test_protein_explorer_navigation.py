import sqlite3
import time
from types import SimpleNamespace

import pandas as pd
import pytest
from PySide6.QtWidgets import QApplication, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget

from pichanalysis.core.project import create_project
from pichanalysis.core.protein_explorer import ProteinExplorerService, identity_from_record
from pichanalysis.ui.cross_module_actions import attach_protein_explorer_action
from pichanalysis.ui.protein_explorer_page import ProteinExplorerPage
from pichanalysis.ui.protein_explorer_page import AnnotationSection
from pichanalysis.core.protein_annotations import AnnotationResult
from pichanalysis.core import cross_module_integration as integration


@pytest.fixture(scope="module")
def app(): return QApplication.instance() or QApplication([])


def test_differential_context_preserves_contrast_method_and_isoform(tmp_path):
    project=create_project(tmp_path,"P")
    identity=identity_from_record(project,"differential","old-run",{
        "source_row":"7","original_identifier":"P12345-2","uniprot_accession":"P12345-2",
        "feature_id":"F7","logFC":"-2","classification":"Lower in B"},
        {"dataset_name":"Frozen dataset","condition_A":"Control","condition_B":"Treatment",
         "statistical_method":"limma","contrast":"Treatment - Control"})
    assert identity.entity_type=="isoform" and identity.identifiers["uniprot_accession"]==("P12345-2",)
    assert identity.context["source_run_id"]=="old-run"
    assert identity.context["contrast"]=="Treatment - Control"
    assert identity.context["statistical_method"]=="limma"


def test_ambiguous_and_group_records_are_not_resolved_to_first_protein(tmp_path):
    project=create_project(tmp_path,"P")
    ambiguous=identity_from_record(project,"mapping","m1",{"original_id":"X","uniprot_accession":"P1;P2","mapping_status":"ambiguous"},{})
    group=identity_from_record(project,"presence_absence","p1",{"original_id":"P1;P2","uniprot_accession":"P1;P2","protein_group":"true"},{})
    assert ambiguous.entity_type=="ambiguous" and ambiguous.identifiers["uniprot_accession"]==("P1","P2")
    assert group.entity_type=="protein_group" and group.source_row==""
    assert "|ambiguous|" in ambiguous.key and "|protein_group|" in group.key


def test_source_row_prevents_group_results_leaking_to_individual_components(tmp_path):
    project=create_project(tmp_path,"P");service=ProteinExplorerService(project)
    group=identity_from_record(project,"presence_absence","p1",{"source_row":"3","original_id":"P1;P2","uniprot_accession":"P1;P2","protein_group":"true"},{})
    frame=pd.DataFrame({"source_row":["1","3"],"uniprot_accession":["P1","P1;P2"],"classification":["individual","group"]})
    rows=service._matching_rows(frame,group)
    assert rows.classification.tolist()==["group"]


def test_shared_action_forwards_complete_selected_record(app):
    page=QWidget();page.setLayout(QVBoxLayout());table=QTableWidget(1,3)
    table.setHorizontalHeaderLabels(["feature_id","uniprot_accession","source_row"])
    for column,value in enumerate(("F1","P12345-2","8")):table.setItem(0,column,QTableWidgetItem(value))
    page.layout().addWidget(table);page.outputs=SimpleNamespace(metadata={"run_id":"frozen","snapshot_id":"s1"})
    captured=[];attach_protein_explorer_action(page,"reactome",lambda *args:captured.append(args))
    page.show();table.selectRow(0);page.protein_explorer_button.click()
    assert captured[0][0:2]==("reactome","frozen")
    assert captured[0][2]=={"feature_id":"F1","uniprot_accession":"P12345-2","source_row":"8"}
    assert captured[0][3]["snapshot_id"]=="s1"
    page.close()


def test_historical_inverse_navigation_uses_frozen_index_only(tmp_path):
    project=create_project(tmp_path,"P");root=project.root/"analyses/integration";root.mkdir(parents=True)
    path=root/"cross_module_index.sqlite"
    with sqlite3.connect(path) as connection:
        connection.executescript("""
        CREATE TABLE runs(module TEXT,run_id TEXT,status TEXT,run_path TEXT,created_at TEXT,snapshot TEXT,project_id TEXT,input_hash TEXT,matrix_hash TEXT,lineage_source TEXT);
        CREATE TABLE records(id INTEGER PRIMARY KEY,module TEXT,run_id TEXT,record_type TEXT,record_index INTEGER,feature_id TEXT,source_row INTEGER,original_identifier TEXT,target TEXT,artifact TEXT);
        CREATE TABLE identifiers(record_id INTEGER,type TEXT,value TEXT);
        INSERT INTO runs VALUES('gsea','g1','Ready','frozen','2026-01-01','go-s1','p','','','Frozen ranking');
        INSERT INTO records VALUES(1,'gsea','g1','leading_edge',0,'F1',1,'P12345','GO:1','results.csv');
        INSERT INTO identifiers VALUES(1,'uniprot','P12345');
        """)
    identity=identity_from_record(project,"differential","d1",{"uniprot_accession":"P12345"},{})
    state,frame=ProteinExplorerService(project).historical_results(identity)
    assert "frozen" in state.lower() and frame.iloc[0].record_type=="leading_edge"
    assert "not entity-level" in frame.iloc[0].historical_result_notice


def test_cross_project_contexts_do_not_share_tabs(app,tmp_path):
    active=create_project(tmp_path,"Active");page=ProteinExplorerPage();page.set_project(active)
    a=identity_from_record(active,"experiment_comparison","c1",{"uniprot_accession":"P1"},{"source_project":"X:/project-a"})
    b=identity_from_record(active,"experiment_comparison","c1",{"uniprot_accession":"P1"},{"source_project":"X:/project-b"})
    page.open_identity(a);page.open_identity(b)
    assert a.key!=b.key and page.cards.count()==2
    assert a.context["project"]=="X:/project-a" and b.context["project"]=="X:/project-b"


def test_old_project_without_historical_index_reports_unavailable(tmp_path):
    project=create_project(tmp_path,"Old")
    identity=identity_from_record(project,"mapping","m",{"original_id":"X"},{})
    state,frame=ProteinExplorerService(project).historical_results(identity)
    assert "unavailable" in state.lower() and frame.empty


def test_closing_card_during_async_query_keeps_worker_alive_safely(app,tmp_path):
    project=create_project(tmp_path,"Async");entity=identity_from_record(project,"mapping","m",{"uniprot_accession":"P1"},{})
    class Slow:
        def query(self,*args):time.sleep(.05);return AnnotationResult("Localization","Available")
    section=AnnotationSection(Slow(),"Localization",entity,lambda x:None);section.start();worker=section.worker;finished=[];worker.finished.connect(lambda:finished.append(True))
    section.deleteLater();app.processEvents()
    assert worker.isRunning()
    deadline=time.time()+2
    while not finished and time.time()<deadline:app.processEvents();time.sleep(.01)
    assert finished


def test_gsea_adapter_separates_documented_members_and_leading_edge(monkeypatch,tmp_path):
    from pichanalysis.core import gsea_analysis
    monkeypatch.setattr(gsea_analysis,"load_run",lambda project,run:{"root":tmp_path,"metadata":{"run_id":run},"tables":{
        "gene_sets":pd.DataFrame({"collection":["GO_BP","GO_BP"],"set_id":["GO:1","GO:1"],"gene_id":["1","2"]}),
        "results":pd.DataFrame({"collection":["GO_BP"],"set_id":["GO:1"],"leading_edge_genes":["2"],"status":["significant_positive"],"fdr":["0.01"]})}})
    loaded=integration._historical_gsea(SimpleNamespace(),"g1")
    assert set(loaded["tables"]["documented_members"].membership_role)=={"documented_set_member"}
    leading=loaded["tables"]["leading_edge_members"]
    assert leading.ncbi_gene_id.tolist()==["2"] and "fdr" not in leading


def test_comparison_adapter_preserves_external_projects_without_writing_them(monkeypatch,tmp_path):
    from pichanalysis.core import experiment_comparison
    loaded={"run_root":tmp_path,"config":{"comparison_type":"uniprot","a":{"source_project":"X:/A"},"b":{"source_project":"X:/B"}},
            "manifest":{"status":"Ready"},"tables":{"shared":pd.DataFrame({"comparison_entity":["P1"]})}}
    monkeypatch.setattr(experiment_comparison,"load_run",lambda project,run:loaded)
    result=integration._historical_comparison(SimpleNamespace(),"c1")
    assert result["tables"]["shared"].uniprot_accession.tolist()==["P1"]
    assert result["metadata"]["source_projects"]==["X:/A","X:/B"]
