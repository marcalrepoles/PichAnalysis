"""Conservative overlays of frozen experimental results on pathway entities."""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import pandas as pd

from .pathway_explorer import ExperimentalLayer, PathwayModel

IDENTIFIER_COLUMNS = {
    "uniprot": ("uniprot_accession", "UniProt", "canonical_uniprot"),
    "gene_symbol": ("gene_symbol", "Gene_symbol"),
    "ncbi_gene": ("ncbi_gene_id", "NCBI_Gene_ID"),
    "original": ("original_identifier", "original_id", "input_id", "feature_id"),
}
MISSING = "No information available"
LAYER_TYPES = ("Presence/Absence","Differential Expression","Log2 Fold Change","Experiment Comparison","Mitochondrial Evidence","mtDNA Evidence","GSEA Leading Edge","Custom Protein Set")
RUN_ROOTS = {
    "Presence/Absence":"analyses/presence_absence/runs",
    "Differential Expression":"analyses/Differential/Statistics/runs",
    "Log2 Fold Change":"analyses/Differential/Statistics/runs",
    "Experiment Comparison":"analyses/experiment_comparison/runs",
    "Mitochondrial Evidence":"analyses/MitoCarta/runs",
    "mtDNA Evidence":"analyses/mtDNA/runs",
    "GSEA Leading Edge":"analyses/GSEA/runs",
}


@dataclass(frozen=True)
class OverlaySource:
    layer_type: str
    run_id: str
    project: str
    table: str
    identifier_type: str
    identifier_column: str
    value_column: str = ""
    classification_column: str = ""
    tested_column: str = ""
    imputed_column: str = ""
    context: dict[str, Any] | None = None


def discover_frozen_tables(project, layer_type: str) -> list[dict[str,Any]]:
    """List existing CSV artifacts only; choosing one never runs an analysis."""
    relative=RUN_ROOTS.get(layer_type)
    if not relative:return []
    root=Path(project.root)/relative
    results=[]
    for run in sorted((item for item in root.iterdir() if item.is_dir()),reverse=True) if root.is_dir() else []:
        for table in sorted(run.rglob("*.csv")):
            try:columns=list(pd.read_csv(table,nrows=0).columns)
            except (OSError,ValueError):continue
            results.append({"run_id":run.name,"path":str(table),"relative_path":table.relative_to(project.root).as_posix(),"columns":columns,"project":str(project.root),"experiment":project.config.get("experiment",{}).get("name",project.name),"dataset":project.config.get("input",{}).get("dataset_name",project.name)})
    return results


def suggested_fields(columns: list[str], layer_type: str) -> dict[str,str]:
    lowered={name.casefold():name for name in columns}
    def first(names):return next((lowered[name.casefold()] for name in names if name.casefold() in lowered),"")
    return {"identifier_column":first(("uniprot_accession","UniProt","comparison_entity","gene_id","original_identifier","source_row")),
        "value_column":first(("log2FC","B_oriented_effect","effect","NES")) if layer_type in {"Log2 Fold Change","Differential Expression"} else "",
        "classification_column":first(("classification","comparison_class","result_class","status","membership_role")),
        "tested_column":first(("tested","A_tested","combined_tested")),"imputed_column":first(("imputed","is_imputed"))}


def load_frozen_table(path: Path, project_root: Path) -> pd.DataFrame:
    path=Path(path).resolve();root=Path(project_root).resolve()
    if path!=root and root not in path.parents:raise ValueError("Frozen overlay table is outside the selected project.")
    return pd.read_csv(path,dtype=str,keep_default_na=False)


def _tokens(value: Any) -> tuple[str, ...]:
    if value is None or pd.isna(value): return ()
    return tuple(dict.fromkeys(part.strip().upper() for part in str(value).replace("|", ";").replace(",", ";").split(";") if part.strip()))


def entity_identifiers(entity) -> set[str]:
    values={entity.original_identifier,*entity.mapped_identifiers}
    for name in ("uniprot_accession","reference_identifier","gene_symbol","ncbi_gene_id","isoform"):
        values.update(_tokens(entity.attributes.get(name,"")))
    expanded=set()
    for value in values:
        text=str(value).strip().upper()
        if text:
            expanded.add(text);expanded.add(text.split(":",1)[-1])
    return expanded


def _truth(value: Any) -> bool:
    return str(value).strip().casefold() in {"true","1","yes","y"}


def build_layer(model: PathwayModel, frame: pd.DataFrame, source: OverlaySource) -> ExperimentalLayer:
    """Match frozen rows without collapsing ambiguities or multi-entity graphics."""
    if source.identifier_column not in frame:
        raise ValueError(f"Frozen result table has no identifier column: {source.identifier_column}")
    index: dict[str,list[dict[str,Any]]]={}
    for number,record in enumerate(frame.fillna("").to_dict("records"),1):
        frozen=dict(record);frozen["_source_row_number"]=number
        for identifier in _tokens(record.get(source.identifier_column)):index.setdefault(identifier,[]).append(frozen)
    states={};numeric=[]
    for entity in model.entities:
        matches=[]
        for identifier in entity_identifiers(entity):matches.extend(index.get(identifier,[]))
        unique={item["_source_row_number"]:item for item in matches};matches=list(unique.values())
        state={"status":MISSING,"records":matches,"ambiguous":len(matches)>1 or "ambiguous" in entity.entity_type.casefold(),"value":None,"classification":""}
        if matches:
            tested=source.tested_column and all(not _truth(item.get(source.tested_column)) for item in matches)
            imputed=source.imputed_column and all(_truth(item.get(source.imputed_column)) for item in matches)
            classifications=tuple(dict.fromkeys(str(item.get(source.classification_column,"")).strip() for item in matches if str(item.get(source.classification_column,"")).strip()))
            values=[pd.to_numeric(item.get(source.value_column),errors="coerce") for item in matches] if source.value_column else []
            valid=[float(value) for value in values if pd.notna(value)]
            if tested:state["status"]="Not tested"
            elif imputed and source.layer_type.casefold() in {"presence/absence","presence"}:state["status"]="Imputed values are not detection evidence"
            elif len(matches)>1 and (len(set(valid))>1 or len(classifications)>1):state["status"]="Mixed individual results"
            else:state["status"]="Result available"
            state["classification"]="; ".join(classifications)
            if len(valid)==1:state["value"]=valid[0];numeric.append(valid[0])
        states[entity.entity_id]=state
    limit=max((abs(value) for value in numeric),default=0.0)
    legend={"kind":"diverging" if source.layer_type.casefold() in {"log2 fold change","log2fc"} else "categorical","center":0 if source.layer_type.casefold() in {"log2 fold change","log2fc"} else None,"limit":limit or None,"missing":MISSING,"note":"No-information states are never encoded as zero."}
    context={"source":asdict(source),"frozen_results":True,**(source.context or {})}
    return ExperimentalLayer(source.layer_type,context,states,legend,"segments")


def graphic_states(model: PathwayModel, layer: ExperimentalLayer, graphic_id: str) -> list[dict[str,Any]]:
    graphic=next((item for item in model.graphics if item.graphic_id==graphic_id),None)
    if not graphic:return []
    return [{"entity_id":entity_id,**layer.entity_states.get(entity_id,{"status":MISSING,"records":[]})} for entity_id in graphic.entity_ids]


def comparison_context(first: ExperimentalLayer, second: ExperimentalLayer) -> dict[str,Any]:
    keys=("methodology","contrast","orientation","scale","statistical_criteria")
    differences={key:(first.context.get(key),second.context.get(key)) for key in keys if first.context.get(key)!=second.context.get(key)}
    return {"mode_options":["split-node","side-by-side"],"differences":differences,"warning":"Different significance states are not evidence of a statistically demonstrated difference between experiments."}


def export_overlay(model: PathwayModel, layers: list[ExperimentalLayer], destination: Path, visual: dict[str,Any]|None=None) -> Path:
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=False)
    rows=[]
    for layer_index,layer in enumerate(layers):
        for entity in model.entities:
            state=layer.entity_states.get(entity.entity_id,{"status":MISSING,"records":[]})
            rows.append({"layer":layer_index+1,"layer_type":layer.layer_type,"entity_id":entity.entity_id,"original_identifier":entity.original_identifier,"entity_type":entity.entity_type,"resolution_state":entity.resolution_state,"status":state.get("status",MISSING),"classification":state.get("classification",""),"value":state.get("value"),"record_count":len(state.get("records",[]))})
    pd.DataFrame(rows).to_csv(destination/"overlay_components.csv",index=False)
    payload={"pathway":asdict(model.reference),"pathway_provenance":model.provenance,"layers":[{"layer_type":item.layer_type,"context":item.context,"legend":item.legend,"display_mode":item.display_mode} for item in layers],"visual_parameters":visual or {},"limitations":[*model.limitations,"Results were associated without averaging multi-entity elements or inferring complex assembly, activity or metabolic flux."],"redistribution_note":"KEGG resources are not included in this export; applicable KEGG terms remain in force."}
    (destination/"overlay_provenance.json").write_text(json.dumps(payload,indent=2,default=str)+"\n",encoding="utf-8")
    return destination
