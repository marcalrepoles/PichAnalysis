import json

import pandas as pd
from PySide6.QtWidgets import QApplication

from pichanalysis.core.pathway_explorer import BiologicalEntity, ExperimentalLayer, GraphicElement, PathwayModel, PathwayRef
from pichanalysis.core.pathway_overlays import OverlaySource, build_layer, comparison_context, export_overlay, graphic_states
from pichanalysis.ui.pathway_explorer_page import PathwayCard


def model():
    entities=[
        BiologicalEntity("p1","P1","protein",mapped_identifiers=("UniProt:P1",),attributes={"uniprot_accession":"P1"}),
        BiologicalEntity("p2","P2","protein",mapped_identifiers=("UniProt:P2",),attributes={"uniprot_accession":"P2"}),
        BiologicalEntity("amb","GROUP","ambiguous",mapped_identifiers=("UniProt:P1","UniProt:P2")),
    ]
    graphics=[GraphicElement("g1","1",0,"complex","rectangle",50,30,60,20,(),("p1","p2")),GraphicElement("g2","2",0,"P1","rectangle",50,70,60,20,(),("p1",))]
    return PathwayModel(PathwayRef("KEGG","hsa1","hsa","9606","S1","project",{"origin":"differential"}),"hsa1","Fixture",entities,graphics,[],[],{},None,None,{"version":"test","license":"KEGG terms"},[])


def test_matching_preserves_missing_ambiguous_multi_entity_and_zero_center():
    frame=pd.DataFrame({"UniProt":["P1","P2"],"log2FC":[2.0,-1.0],"tested":[True,False],"class":["Increased","Not tested"]})
    source=OverlaySource("Log2 Fold Change","run-1","project","all_results.csv","uniprot","UniProt","log2FC","class","tested",context={"contrast":"A-B","methodology":"limma"})
    layer=build_layer(model(),frame,source)
    assert layer.legend["center"]==0 and layer.legend["limit"]==2
    assert layer.entity_states["p1"]["value"]==2 and layer.entity_states["p2"]["status"]=="Not tested"
    assert layer.entity_states["amb"]["ambiguous"] and layer.entity_states["amb"]["status"]=="Mixed individual results"
    states=graphic_states(model(),layer,"g1")
    assert [item["entity_id"] for item in states]==["p1","p2"]


def test_comparison_export_and_visual_segments(tmp_path):
    first=build_layer(model(),pd.DataFrame({"id":["P1","P2"],"value":[1,-2]}),OverlaySource("Log2FC","A","A","a.csv","uniprot","id","value",context={"contrast":"A-B","scale":"log2"}))
    second=build_layer(model(),pd.DataFrame({"id":["P1"],"state":["Detected"]}),OverlaySource("Presence/Absence","B","B","b.csv","uniprot","id",classification_column="state",context={"contrast":"C-D","scale":"categorical"}))
    comparison=comparison_context(first,second)
    assert comparison["mode_options"]==["split-node","side-by-side"] and "contrast" in comparison["differences"]
    destination=export_overlay(model(),[first,second],tmp_path/"export",{"opacity":0.6,"mode":"split-node"})
    table=pd.read_csv(destination/"overlay_components.csv");meta=json.loads((destination/"overlay_provenance.json").read_text())
    assert len(table)==6 and meta["pathway"]["experimental_context"]["origin"]=="differential"
    app=QApplication.instance() or QApplication([]);card=PathwayCard(model());card.set_layers([first,second])
    assert len(card.view._overlay_items)==5
    png=tmp_path/"overlay.png";card.view.export_graphic(png)
    assert png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n") and png.stat().st_size>100
