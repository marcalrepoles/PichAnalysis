from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
from PySide6.QtWidgets import QApplication

from pichanalysis.core.database_registry import DatabaseState
from pichanalysis.core.project import create_project
from pichanalysis.core.protein_annotations import AnnotationResult, ProteinAnnotationService
from pichanalysis.core.protein_explorer import BiologicalIdentity
from pichanalysis.ui.protein_explorer_page import AnnotationSection


class BaseDB:
    def __init__(self, snapshot=None, tax="9606"): self.snapshot=Path(snapshot) if snapshot else None; self.tax=tax
    def active_snapshot(self): return self.snapshot
    def manifest(self): return {"snapshot_id":"fixture","version":"1","tax_id":self.tax,"taxonomy_id":self.tax,"status":"Ready"}
    def state(self): return DatabaseState.READY if self.snapshot is not None else DatabaseState.NOT_INSTALLED
    def is_ready(self): return self.snapshot is not None


def identity():
    return BiologicalIdentity("9606|protein|p12345|","protein","mapped_unique","9606","Homo sapiens","1","D",
        {"uniprot_accession":("P12345",),"gene_symbol":("GENE1",),"ncbi_gene_id":("1",),"ensembl_gene_id":("ENSG1",)})


def manager_fixture(tmp_path):
    mito=BaseDB(tmp_path)
    pd.DataFrame([{"gene_symbol":"GENE1","ncbi_gene_id":"1","uniprot_accession":"P12345","evidence":"Mass spectrometry","maestro_score":"4"}]).to_csv(tmp_path/"genes.csv",index=False)
    pd.DataFrame([{"gene_symbol":"GENE1","subcompartment":"Matrix"}]).to_csv(tmp_path/"sub.csv",index=False)
    pd.DataFrame([{"gene_symbol":"GENE1","mitopathway":"OXPHOS"}]).to_csv(tmp_path/"path.csv",index=False)
    mito.genes_path=lambda:tmp_path/"genes.csv";mito.subcompartment_membership_path=lambda:tmp_path/"sub.csv";mito.pathway_membership_path=lambda:tmp_path/"path.csv"
    class Loc(BaseDB):
        def query(self,value): return [{"identifier":value,"location":"Nucleus","channel":"experiments","reliability":"Enhanced","score":5,"propagated":0}]
    hpa=Loc(tmp_path);comp=Loc(tmp_path)
    class GO(BaseDB):
        def _query(self,sql,values): return pd.DataFrame([{"db_object_id":"P12345","go_id":"GO:1","aspect":"F","qualifier":"NOT","evidence_code":"IDA","reference":"PMID:1","term_name":"binding"}])
    go=GO(tmp_path)
    kegg=BaseDB(tmp_path);kegg.root=tmp_path
    tables=tmp_path/"tables";tables.mkdir()
    pd.DataFrame({"ncbi_gene_id":["1"],"kegg_gene_id":["hsa:1"]}).to_csv(tables/"ncbi_geneid_to_kegg.tsv",sep="\t",index=False)
    pd.DataFrame({"uniprot_accession":["P12345"],"kegg_gene_id":["hsa:1"]}).to_csv(tables/"uniprot_to_kegg.tsv",sep="\t",index=False)
    pd.DataFrame({"gene_id":["1"],"pathway_id":["hsa00010"]}).to_csv(tables/"gene_to_pathway.tsv",sep="\t",index=False)
    pd.DataFrame({"pathway_id":["hsa00010"],"name":["Path"],"organism_code":["hsa"]}).to_csv(tables/"pathways.tsv",sep="\t",index=False)
    class React(BaseDB):
        def is_core_ready(self):return True
        def core_paths(self):return {"UniProt2Reactome.txt":tmp_path/"u.txt","NCBI2Reactome.txt":tmp_path/"n.txt"}
    (tmp_path/"u.txt").write_text("P12345\tR-HSA-1\tPath\turl\n");(tmp_path/"n.txt").write_text("")
    react=React(tmp_path)
    class Interpro:
        def is_annotation_set_ready(self,*a):return True
        def load_annotation_set(self,*a):return SimpleNamespace(manifest={"interpro_release":"99","annotation_set_id":"set"})
        def find_interpro_memberships(self,*a):return pd.DataFrame([{"uniprot_accession":"P12345","interpro_id":"IPR1","entry_type":"domain"}])
        def find_interpro_locations(self,*a):return pd.DataFrame([{"uniprot_accession":"P12345","interpro_id":"IPR1","start":1,"end":20}])
        def find_pfam_memberships(self,*a):return pd.DataFrame([{"uniprot_accession":"P12345","pfam_id":"PF1","entry_type":"family"}])
        def find_pfam_locations(self,*a):return pd.DataFrame([{"uniprot_accession":"P12345","pfam_id":"PF1","start":3,"end":9}])
    class Complex(BaseDB):
        def get_complexes_for_uniprot(self,x):return [{"complex_id":"CPX-1","recommended_name":"Complex"}]
        def get_direct_participants(self,x):return [{"complex_id":x,"participant":"P12345","stoichiometry":2,"alternative":False}]
        def get_proteins_for_complex(self,x):return [{"complex_id":x,"uniprot_accession":"P12345","stoichiometry":2}]
        def get_nested_complexes(self,x):return [{"parent_complex_id":x,"child_complex_id":"CPX-2"}]
    class String(BaseDB):
        def lookup_alias(self,x):return {"mapping_status":"mapped_unique","candidate_string_ids":["9606.P1"]}
        def lookup_uniprot(self,x):return {"input_identifier":x,"mapping_status":"mapped_unique","candidate_string_ids":["9606.P1"]}
        def get_neighbors(self,x,kind):return [{"protein_a":"9606.P1","protein_b":"9606.P2","combined_score":900,"network_type":kind}]
        def get_protein(self,x):return {"string_protein_id":x,"preferred_name":"PARTNER"}
    class Bio(BaseDB):
        def query(self,*a,**k):return [{"interaction_id":"I1","interaction_type":"physical","experimental_system":"Affinity Capture-MS","publication":"PMID:2","throughput":"High Throughput"}]
    class Mt(BaseDB):
        def search_entities(self,x):return pd.DataFrame([{"entity_key":"G:1","gene_symbol":"GENE1","ncbi_gene_id":"1"}])
        def lookup_gene(self,x):return pd.DataFrame([{"entity_key":"G:1","gene_symbol":"GENE1"}])
        def lookup_uniprot(self,x):return {"entities":pd.DataFrame()}
        def get_evidence_for_entity(self,x):return pd.DataFrame([{"entity_key":x,"evidence_category":"direct","source_name":"NCBI"}])
        def get_categories_for_entity(self,x):return pd.DataFrame([{"entity_key":x,"category":"direct_mtDNA"}])
    manager=SimpleNamespace(mitocarta=mito,hpa=hpa,compartments=comp,gene_ontology=go,reactome=react,interpro=Interpro(),complex_portal=Complex(tmp_path),string=String(tmp_path),biogrid=Bio(tmp_path),mtdna_evidence=Mt(tmp_path))
    manager.active_snapshot=lambda:tmp_path;manager.manifest=lambda:{"snapshot_id":"kegg","tax_id":"9606","version":"1"}
    return manager


def test_all_biological_sections_preserve_source_specific_evidence(tmp_path):
    project=create_project(tmp_path,"P");manager=manager_fixture(tmp_path);service=ProteinAnnotationService(project,manager);entity=identity()
    localization=service.localization(entity)
    assert localization.tables["Human Protein Atlas"].iloc[0].reliability=="Enhanced"
    assert set(localization.tables["COMPARTMENTS"].channel)=={"experiments"}
    assert localization.tables["MitoCarta"].iloc[0].maestro_score=="4"
    functions=service.functions(entity);assert functions.tables["GO annotations"].iloc[0].qualifier=="NOT"
    pathways=service.pathways(entity);assert not pathways.tables["KEGG"].empty and not pathways.tables["Reactome"].empty and not pathways.tables["MitoPathways"].empty
    domains=service.domains(entity);assert domains.tables["InterPro locations"].iloc[0].start==1 and domains.tables["Pfam memberships"].iloc[0].entry_type=="family"
    complexes=service.complexes(entity);assert not complexes.tables["Subcomplexes"].empty
    interactions=service.interactions(entity);assert not interactions.tables["STRING functional"].empty and not interactions.tables["STRING physical"].empty and interactions.tables["BioGRID evidence"].iloc[0].interaction_type=="physical"
    mtdna=service.mtdna(entity);assert mtdna.tables["Evidence"].iloc[0].evidence_category=="direct"
    external=service.search_external("GENE1","9606");assert any(hit.identity.mapping_source=="mtDNA Evidence" for hit in external)


def test_absent_incompatible_and_export_provenance(tmp_path):
    project=create_project(tmp_path,"P");manager=manager_fixture(tmp_path);manager.hpa.tax="10090";service=ProteinAnnotationService(project,manager)
    result=service.query("Localization",identity());assert "incompatible organism" in result.state
    out=service.export(result,identity(),tmp_path/"export")
    text=(out/"provenance.json").read_text();assert "No annotation is not evidence" in text and "queried_identifiers" in text


def test_isoform_specific_sources_do_not_fall_back_to_gene_or_canonical_complex(tmp_path):
    project=create_project(tmp_path,"Isoform");manager=manager_fixture(tmp_path);captured=[]
    manager.gene_ontology._query=lambda sql,values:(captured.append(values) or pd.DataFrame())
    iso=BiologicalIdentity("9606|isoform|p12345-2|","isoform","mapped","9606","Homo sapiens","","D",
                           {"uniprot_accession":("P12345-2",),"gene_symbol":("GENE1",)})
    service=ProteinAnnotationService(project,manager)
    service.functions(iso)
    assert "P12345-2" in captured[0] and "GENE1" not in captured[0]
    result=service.complexes(iso)
    assert result.tables=={} and "isoform-specific" in result.state


@pytest.fixture(scope="module")
def app():return QApplication.instance() or QApplication([])


def test_async_result_is_bound_to_card_token(app):
    fake=SimpleNamespace(query=lambda section,entity:AnnotationResult(section,"Available",{"x":pd.DataFrame({"id":[entity.key]})}),export=lambda *a:None)
    first=AnnotationSection(fake,"Localization",identity(),lambda x:None)
    wrong=AnnotationResult("Localization","Wrong",{})
    first.show_result(wrong,"another-card")
    assert first.result is None
    first.show_result(fake.query("Localization",identity()),first.token)
    assert first.state.text()=="Available"
    paged=AnnotationResult("Localization","Available",{"x":pd.DataFrame({"id":range(600)})})
    first.show_result(paged,first.token);assert first.tables.currentWidget().rowCount()==250
    first.change_page(1);assert "Page 2 of 3" in first.page_label.text()
