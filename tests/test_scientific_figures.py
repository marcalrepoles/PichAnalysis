import json
from pathlib import Path
import pandas as pd
import pytest
from pichanalysis.core.scientific_figures import ScientificFigure,export_figure,frequency_pages,sha256

def test_frequency_pages_are_descending_stable_and_default_twenty():
    frame=pd.DataFrame({"term":[f"T{i:02d}" for i in range(25)],"count":[i%7 for i in range(25)],"proteins":[f"P{i}" for i in range(25)]})
    pages=frequency_pages(frame,"term","count")
    assert [len(page) for page in pages]==[20,5]
    combined=pd.concat(pages,ignore_index=True)
    assert combined["count"].tolist()==sorted(frame["count"],reverse=True)
    tied=combined[combined["count"].eq(6)]["term"].tolist();assert tied==sorted(tied)
    with pytest.raises(ValueError):frequency_pages(frame,"term","count",0)

def test_figure_export_preserves_frozen_bytes_data_and_vector_claim(tmp_path):
    source=tmp_path/"figure.svg";source.write_text('<svg xmlns="http://www.w3.org/2000/svg"><rect width="1" height="1"/></svg>')
    data=tmp_path/"figure.csv";pd.DataFrame({"protein":["P1"],"value":[2]}).to_csv(data,index=False)
    figure=ScientificFigure("m|r|figure.svg","m","r","Figure",source,"svg","vector",(data,),{"parameters":{"top_n":20}},{"snapshot":"S1","input_lineage":"H","source_sha256":sha256(source)})
    output=export_figure(figure,tmp_path/"export",visual_parameters={"title":"Custom presentation title","width":8})
    manifest=json.loads((output/"figure_manifest.json").read_text())
    assert (output/source.name).read_bytes()==source.read_bytes()
    assert pd.read_csv(output/"data/figure.csv").to_dict("records")==[{"protein":"P1","value":2}]
    assert manifest["fully_vector"] is True and manifest["source_sha256"]==manifest["exported_sha256"]
    assert manifest["visual_parameters"]["title"]=="Custom presentation title"
