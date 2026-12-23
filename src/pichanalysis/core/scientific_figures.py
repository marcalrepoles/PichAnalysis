"""Catalog and export existing frozen figures without recalculating analyses."""
from __future__ import annotations
import hashlib,json,shutil
from dataclasses import dataclass
from pathlib import Path
import pandas as pd
from .consolidated_report import discover_runs

FIGURE_SUFFIXES={".png":"raster",".pdf":"document",".svg":"vector"}

@dataclass(frozen=True)
class ScientificFigure:
    figure_id:str;module:str;run_id:str;label:str;path:Path;format:str;representation:str
    data_files:tuple[Path,...];metadata:dict;provenance:dict

def sha256(path):
    digest=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):digest.update(block)
    return digest.hexdigest()

def catalog(project):
    figures=[]
    for run in discover_runs(project):
        if run.status!="Ready":continue
        paths=[]
        for path in run.source_path.rglob("*"):
            if path.is_file() and path.suffix.lower() in FIGURE_SUFFIXES:paths.append(path)
        tables=tuple(sorted(run.source_path.rglob("*.csv")))
        for path in sorted(paths):
            relative=path.relative_to(run.source_path).as_posix();stem=path.stem.casefold();related=tuple(item for item in tables if item.stem.casefold()==stem or stem in item.stem.casefold() or item.stem.casefold() in stem)
            figures.append(ScientificFigure(f"{run.module}|{run.run_id}|{relative}",run.module,run.run_id,path.stem.replace("_"," ").title(),path,path.suffix.lower()[1:],FIGURE_SUFFIXES[path.suffix.lower()],related,run.metadata,{"snapshot":run.snapshot,"input_lineage":run.input_lineage,"source_sha256":sha256(path)}))
    return figures

def frequency_pages(frame:pd.DataFrame,label_column:str,count_column:str,page_size:int=20):
    if page_size<1:raise ValueError("Frequency page size must be positive.")
    if label_column not in frame or count_column not in frame:raise ValueError("Frequency columns are unavailable.")
    ordered=frame.copy();ordered[count_column]=pd.to_numeric(ordered[count_column],errors="coerce")
    ordered=ordered.dropna(subset=[count_column]).sort_values([count_column,label_column],ascending=[False,True],kind="stable").reset_index(drop=True)
    return tuple(ordered.iloc[start:start+page_size].copy() for start in range(0,len(ordered),page_size))

def export_figure(figure:ScientificFigure,destination:Path,include_data=True,visual_parameters=None):
    destination=Path(destination)
    if destination.exists():raise FileExistsError("Figure export destination already exists.")
    destination.mkdir(parents=True);copied=destination/figure.path.name;shutil.copy2(figure.path,copied)
    data=[]
    if include_data:
        folder=destination/"data";folder.mkdir()
        for source in figure.data_files:
            target=folder/source.name;shutil.copy2(source,target);data.append({"file":target.relative_to(destination).as_posix(),"sha256":sha256(target)})
        if not data:folder.rmdir()
    manifest={"figure_id":figure.figure_id,"module":figure.module,"run_id":figure.run_id,"source_file":str(figure.path),"exported_file":copied.name,"format":figure.format,"representation":figure.representation,"fully_vector":figure.representation=="vector","source_sha256":figure.provenance["source_sha256"],"exported_sha256":sha256(copied),"data":data,"metadata":figure.metadata,"provenance":figure.provenance,"visual_parameters":visual_parameters or {},"note":"Existing frozen figure copied without recalculating scientific results."}
    (destination/"figure_manifest.json").write_text(json.dumps(manifest,indent=2,default=str)+"\n",encoding="utf-8");return destination
