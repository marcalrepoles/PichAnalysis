from types import SimpleNamespace

import pandas as pd
from PySide6.QtWidgets import QApplication

from pichanalysis.core.pathway_overlays import OverlaySource, build_layer, discover_frozen_tables, load_frozen_table, suggested_fields
from pichanalysis.ui.pathway_explorer_page import PathwayCard
from test_pathway_overlays import model


def test_frozen_run_discovery_and_explicit_column_connection(tmp_path):
    table=tmp_path/"analyses/Differential/Statistics/runs/R1/tables/all_results.csv";table.parent.mkdir(parents=True)
    pd.DataFrame({"uniprot_accession":["P1"],"log2FC":[1.5],"tested":[True]}).to_csv(table,index=False)
    project=SimpleNamespace(root=tmp_path,name="P",config={"experiment":{"name":"E"},"input":{"dataset_name":"D"}})
    found=discover_frozen_tables(project,"Log2 Fold Change")
    assert len(found)==1 and found[0]["run_id"]=="R1" and found[0]["experiment"]=="E"
    fields=suggested_fields(found[0]["columns"],"Log2 Fold Change")
    frame=load_frozen_table(table,tmp_path);layer=build_layer(model(),frame,OverlaySource("Log2 Fold Change","R1",str(tmp_path),found[0]["relative_path"],"explicit",context={"experiment":"E","dataset":"D"},**fields))
    assert layer.entity_states["p1"]["value"]==1.5 and layer.context["frozen_results"] is True


def test_side_by_side_uses_equal_comparable_scale_and_independent_marker():
    app=QApplication.instance() or QApplication([]);m=model()
    a=build_layer(m,pd.DataFrame({"id":["P1"],"v":[1]}),OverlaySource("Log2FC","A","P","a.csv","explicit","id","v",context={"scale":"log2"}))
    b=build_layer(m,pd.DataFrame({"id":["P1"],"v":[-3]}),OverlaySource("Log2FC","B","P","b.csv","explicit","id","v",context={"scale":"log2"}))
    marker=build_layer(m,pd.DataFrame({"id":["P1"],"state":["Supported"]}),OverlaySource("mtDNA Evidence","M","P","m.csv","explicit","id",classification_column="state"))
    card=PathwayCard(m);card.set_layers([a,b]);assert a.legend["limit"]==b.legend["limit"]==3
    card.mode.setCurrentIndex(1);assert not card.comparison_view.isHidden()
    card.set_layers([a,marker]);assert "Independent corner markers" in card.legend.text()
