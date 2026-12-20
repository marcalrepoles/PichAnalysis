import io
import json
import tarfile

from PySide6.QtGui import QColor,QImage
from PySide6.QtWidgets import QApplication

from pichanalysis.core.database_manager import DatabaseManager
from pichanalysis.core.pathway_explorer import PathwayRef,ReactomePathwayRepository
from pichanalysis.core.project import create_project
from pichanalysis.ui.pathway_explorer_page import PathwayCard,PathwayExplorerPage


def app():return QApplication.instance() or QApplication([])


def source(root):
    root.mkdir(parents=True);files={
        "ReactomePathways.txt":"R-HSA-1\tParent pathway\tHomo sapiens\nR-HSA-2\tChild pathway\tHomo sapiens\nR-MMU-3\tMouse pathway\tMus musculus\n",
        "ReactomePathwaysRelation.txt":"R-HSA-1\tR-HSA-2\n",
        "UniProt2Reactome.txt":"P04637\tR-HSA-2\tTP53\tTAS\tHomo sapiens\nP04637-2\tR-HSA-2\tTP53 isoform\tIEA\tHomo sapiens\n",
        "NCBI2Reactome.txt":"7157\tR-HSA-2\tTP53\tTAS\tHomo sapiens\n",
        "humanPathwaysWithDiagrams.txt":"R-HSA-2\n",
        "pathway2summation.txt":"R-HSA-1\tParent summary\nR-HSA-2\tChild summary\n"}
    for name,text in files.items():(root/name).write_text(text,encoding="utf-8")
    return root


def manager_fixture(tmp_path,diagram=True):
    app();manager=DatabaseManager(tmp_path/"db");core=manager.reactome.install_from_directory(source(tmp_path/"source"));manifest=manager.reactome.manifest(core);manifest["release_version"]="97";manager.reactome._write_manifest(core,manifest)
    if diagram:
        image=QImage(160,100,QImage.Format.Format_RGB32);image.fill(QColor("white"));png=tmp_path/"R-HSA-2.png";assert image.save(str(png),"PNG")
        archive=tmp_path/"diagrams.tgz"
        with tarfile.open(archive,"w:gz") as bundle:
            payload=png.read_bytes();info=tarfile.TarInfo("official/R-HSA-2.png");info.size=len(payload);bundle.addfile(info,io.BytesIO(payload))
        staging=manager.reactome.create_diagram_staging();manager.reactome.install_diagrams(staging,archive,{"source":"fixture","sha256":"fixture"})
    return manager


def install_kegg_fixture(manager):
    snapshot=manager.snapshots_root/"K1"
    for folder in ("tables","kgml","images","entries","metadata"): (snapshot/folder).mkdir(parents=True,exist_ok=True)
    (snapshot/"manifest.json").write_text(json.dumps({"status":"Ready","snapshot_id":"K1","version":"test","organism":{"code":"hsa","taxonomy_id":"9606"}}))
    (manager.active_pointer).parent.mkdir(parents=True,exist_ok=True);manager.active_pointer.write_text(json.dumps({"snapshot_id":"K1"}))
    (snapshot/"tables/pathways.tsv").write_text("pathway_id\tname\torganism_code\nhsa00010\tKEGG fixture\thsa\n")
    (snapshot/"tables/genes.tsv").write_text("gene_id\tkegg_gene_id\tsymbol\traw_description\n1\thsa:1\tA\tA\n")
    (snapshot/"tables/gene_to_pathway.tsv").write_text("gene_id\tpathway_id\n1\thsa00010\n")
    (snapshot/"kgml/hsa00010.xml").write_text('<pathway name="path:hsa00010" org="hsa" title="KEGG fixture"><entry id="1" name="hsa:1" type="gene"><graphics name="A" type="rectangle" x="20" y="20" width="20" height="10"/></entry></pathway>')
    return snapshot


def test_reactome_search_source_species_hierarchy_and_reference_associations(tmp_path):
    repository=ReactomePathwayRepository(manager_fixture(tmp_path))
    assert repository.search("R-HSA-2",exact=True).name.tolist()==["Child pathway"]
    assert repository.search("TP53").pathway_id.tolist()==["R-HSA-2"]
    assert repository.search("P04637-2").pathway_id.tolist()==["R-HSA-2"]
    assert not repository.search("Mouse pathway").shape[0]
    model=repository.load("R-HSA-2")
    assert model.hierarchy==[{"relationship":"parent pathway","stable_id":"R-HSA-1","name":"Parent pathway"}]
    assert {entity.entity_type for entity in model.entities}=={"ReferenceEntityAssociation"}
    assert {entity.attributes["reference_identifier"] for entity in model.entities}=={"P04637","P04637-2","7157"}
    assert all("PhysicalEntity" in entity.resolution_state for entity in model.entities)
    assert model.graphics==[] and model.reactions==[] and model.image_path
    assert model.provenance["license"]=="Data: CC0; pathway diagrams: CC BY 4.0"
    assert all(item["sha256"] for item in model.provenance["files"])


def test_static_reactome_card_and_tabular_fallback(tmp_path):
    model=ReactomePathwayRepository(manager_fixture(tmp_path)).load("R-HSA-2");card=PathwayCard(model)
    assert card.view._rectangles=={} and card.components.rowCount()==3 and card.hierarchy.rowCount()==1
    assert "static" in " ".join(model.limitations).lower()
    manager=manager_fixture(tmp_path/"without",diagram=False);model=ReactomePathwayRepository(manager).load("R-HSA-2")
    assert model.image_path is None and model.entities


def test_all_sources_filter_and_simultaneous_source_identity(tmp_path):
    app();manager=manager_fixture(tmp_path);install_kegg_fixture(manager);project=create_project(tmp_path,"Project");page=PathwayExplorerPage(manager);page.set_project(project)
    assert page.results.rowCount()==3
    page.source.setCurrentIndex(page.source.findData("Reactome"));page.search();assert page.results.rowCount()==2
    reactome=PathwayRef("Reactome","R-HSA-2","R-HSA","9606",manager.reactome.active_snapshot().name,str(project.root))
    kegg=PathwayRef("KEGG","hsa00010","hsa","9606","K1",str(project.root))
    page.open_reference(reactome);page.open_reference(reactome);page.open_reference(kegg);assert len(page._cards)==2 and {item.source for item in page._refs.values()}=={"KEGG","Reactome"}
    for worker in list(page._workers.values()):worker.wait()
    QApplication.processEvents()
    state=json.loads((project.root/"annotations/pathway_explorer_state.json").read_text())
    assert {item["source"] for item in state["open_tabs"]}=={"KEGG","Reactome"}


def test_historical_snapshot_and_organism_mismatch_are_explicit(tmp_path):
    manager=manager_fixture(tmp_path);repository=ReactomePathwayRepository(manager,"missing")
    assert "unavailable" in repository.state.lower()
    page=PathwayExplorerPage(manager);page.project=create_project(tmp_path,"Project")
    try:page.open_pathway("Reactome","R-HSA-2",organism="R-MMU")
    except ValueError as error:assert "belongs to organism" in str(error)
    else:assert False
