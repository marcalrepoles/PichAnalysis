import json
from pathlib import Path

import pandas as pd
from PySide6.QtGui import QColor, QImage
from PySide6.QtWidgets import QApplication

from pichanalysis.core.pathway_explorer import (KEGGPathwayRepository, PathwayRef,
    load_navigation_state, parse_kgml, save_navigation_state)
from pichanalysis.core.project import create_project
from pichanalysis.ui.pathway_explorer_page import PathwayCard, PathwayExplorerPage


KGML = b'''<?xml version="1.0"?>
<pathway name="path:hsa00010" org="hsa" number="00010" title="Fixture pathway" image="https://www.kegg.jp/kegg/pathway/hsa/hsa00010.png">
 <entry id="1" name="hsa:1 hsa:2" type="gene"><graphics name="A, B" fgcolor="#000000" bgcolor="#BFFFBF" type="rectangle" x="50" y="40" width="46" height="17"/></entry>
 <entry id="2" name="cpd:C00001" type="compound"><graphics name="C00001" type="circle" x="120" y="40" width="8" height="8"/></entry>
 <entry id="3" name="hsa:1" type="gene"><graphics name="A" type="rectangle" x="50" y="90" width="46" height="17"/></entry>
 <entry id="4" name="group:fixture" type="group"><component id="1"/><component id="3"/><graphics name="complex" type="rectangle" x="80" y="120" width="60" height="20"/></entry>
 <relation entry1="1" entry2="3" type="PPrel"><subtype name="activation" value="--&gt;"/></relation>
 <reaction id="2" name="rn:R00001" type="reversible"><substrate id="2" name="cpd:C00001"/><product id="5" name="cpd:C00002"/></reaction>
</pathway>'''


def app():
    return QApplication.instance() or QApplication([])


class Manager:
    def __init__(self,root):
        self.snapshots_root=Path(root)/"kegg/hsa/snapshots";self.snapshot=self.snapshots_root/"S1"
    def active_snapshot(self):return self.snapshot
    def manifest(self,snapshot=None):return json.loads(((snapshot or self.snapshot)/"manifest.json").read_text())


def fixture(tmp_path):
    manager=Manager(tmp_path);snapshot=manager.snapshot
    for folder in ("tables","kgml","images","entries","metadata"): (snapshot/folder).mkdir(parents=True,exist_ok=True)
    (snapshot/"manifest.json").write_text(json.dumps({"status":"Ready","snapshot_id":"S1","version":"2026-test","source_base_url":"https://rest.kegg.jp","completed_at":"2026-01-01","organism":{"code":"hsa","taxonomy_id":"9606"}}))
    pd.DataFrame([{"pathway_id":"hsa00010","name":"Glycolysis fixture","organism_code":"hsa"},{"pathway_id":"map00020","name":"Reference TCA fixture","organism_code":"map"}]).to_csv(snapshot/"tables/pathways.tsv",sep="\t",index=False)
    pd.DataFrame([{"gene_id":"1","kegg_gene_id":"hsa:1","symbol":"GENEA","raw_description":"GENEA; fixture"}]).to_csv(snapshot/"tables/genes.tsv",sep="\t",index=False)
    pd.DataFrame([{"gene_id":"1","pathway_id":"hsa00010"}]).to_csv(snapshot/"tables/gene_to_pathway.tsv",sep="\t",index=False)
    pd.DataFrame([{"kegg_gene_id":"hsa:1","ncbi_gene_id":"1"}]).to_csv(snapshot/"tables/kegg_to_ncbi_geneid.tsv",sep="\t",index=False)
    pd.DataFrame([{"kegg_gene_id":"hsa:1","uniprot_accession":"P00001"}]).to_csv(snapshot/"tables/kegg_to_uniprot.tsv",sep="\t",index=False)
    (snapshot/"kgml/hsa00010.xml").write_bytes(KGML)
    (snapshot/"entries/hsa00010.txt").write_text("ENTRY       hsa00010\nCLASS       Metabolism; Carbohydrate metabolism\n///\n")
    image=QImage(200,160,QImage.Format.Format_RGB32);image.fill(QColor("white"));assert image.save(str(snapshot/"images/hsa00010.png"),"PNG")
    return manager


def test_kgml_preserves_entities_graphics_groups_relations_and_reactions():
    ref=PathwayRef("KEGG","hsa00010","hsa","9606","S1")
    model=parse_kgml(KGML,ref)
    assert {entity.entity_type for entity in model.entities}=={"gene","compound","group"}
    assert {entity.original_identifier for entity in model.entities}>={"hsa:1","hsa:2","cpd:C00001"}
    assert len(model.entity_occurrences("gene:hsa:1"))==2
    assert model.groups["4"]==("1","3")
    assert model.relations[0].subtypes==(("activation","-->"),)
    assert model.reactions[0].reaction_type=="reversible"
    assert model.reactions[0].substrates==("cpd:C00001",) and model.reactions[0].products==("cpd:C00002",)


def test_local_catalog_search_scope_provenance_and_static_fallback(tmp_path):
    app();manager=fixture(tmp_path);repository=KEGGPathwayRepository(manager)
    assert repository.search("hsa00010",exact=True).iloc[0].category.startswith("Metabolism")
    assert repository.search("GENEA").pathway_id.tolist()==["hsa00010"]
    catalog=repository.catalog().set_index("pathway_id")
    assert catalog.loc["hsa00010","map_scope"]=="organism-specific"
    assert catalog.loc["map00020","map_scope"]=="reference"
    assert catalog.loc["map00020","tax_id"]==""
    model=repository.load("hsa00010")
    assert model.provenance["snapshot_id"]=="S1" and len(model.provenance["files"])==3
    assert all("sha256" in item for item in model.provenance["files"])
    assert set(next(item for item in model.entities if item.original_identifier=="hsa:1").mapped_identifiers)=={"ncbi_gene_id:1","uniprot_accession:P00001"}
    (manager.snapshot/"kgml/hsa00010.xml").unlink();model=repository.load("hsa00010")
    assert model.image_path and not model.graphics and "static" in model.limitations[0]


def test_graphic_and_component_selection_are_synchronized(tmp_path):
    app();model=KEGGPathwayRepository(fixture(tmp_path)).load("hsa00010");card=PathwayCard(model)
    card.select_graphic("1:0")
    selected={card.components.item(index.row(),0).text() for index in card.components.selectionModel().selectedRows()}
    assert selected=={"hsa:1","hsa:2"}
    row=next(row for row in range(card.components.rowCount()) if card.components.item(row,0).text()=="hsa:1")
    card.select_component(row,0)
    assert "1:0" in card.details.text() and "3:0" in card.details.text()


def test_project_navigation_state_is_isolated_and_deduplicated(tmp_path):
    first=create_project(tmp_path,"First");second=create_project(tmp_path,"Second")
    ref=PathwayRef("KEGG","hsa00010","hsa","9606","S1",str(first.root))
    save_navigation_state(first,[ref],ref.key,[ref],0)
    assert load_navigation_state(first)["open_tabs"][0]["pathway_id"]=="hsa00010"
    assert load_navigation_state(second)=={}
    app();page=PathwayExplorerPage(fixture(tmp_path/"db"));page.set_project(first)
    page.open_reference(ref);page.open_reference(ref)
    assert len(page._cards)==1


def test_unavailable_snapshot_and_missing_structure_states(tmp_path):
    app();manager=fixture(tmp_path)
    assert "unavailable" in KEGGPathwayRepository(manager,"missing").state.lower()
    (manager.snapshot/"kgml/hsa00010.xml").unlink();(manager.snapshot/"images/hsa00010.png").unlink()
    model=KEGGPathwayRepository(manager).load("hsa00010")
    assert model.image_path is None and model.kgml_path is None
