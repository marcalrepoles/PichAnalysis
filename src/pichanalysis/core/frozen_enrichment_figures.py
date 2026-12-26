"""Regenerate supported enrichment figures from frozen results only."""
import json
from pathlib import Path
from uuid import uuid4

from .resources import r_script
from .scientific_figures import sha256


RECIPES = {
    "kegg": (("KEGG pathways", "enrichment/kegg_pathway", "name", "p_adjust", "target_gene_count", "target_gene_total", "kegg_analysis"),),
    "reactome": (("Reactome pathways", "enrichment/reactome_enrichment", "Pathway", "FDR", "Target_count", "", "reactome"),),
    "mitocarta": (
        ("MitoCarta subcompartment enrichment", "subcompartments/subcompartment_enrichment", "Subcompartment", "FDR", "Target_count", "", "mitocarta"),
        ("MitoPathway enrichment", "mitopathways/mitopathway_enrichment", "MitoPathway", "FDR", "Target_count", "", "mitocarta"),
    ),
}


def regenerate_enrichment(project, run, recipe, parent, runtime):
    allowed=RECIPES.get(run.module, ())
    if recipe not in allowed:
        raise ValueError("The selected run has no supported enrichment plot recipe.")
    title, prefix, label, fdr, count, total, suffix = recipe
    if run.metadata.get("enrichment_status") == "Not applicable" or (
        run.module == "mitocarta" and run.metadata.get("annotation_enrichment_status") == "Not applicable"
    ):
        raise ValueError("Enrichment was not applicable to this run.")
    if not run.run_id or run.run_id in {".",".."} or any(char in run.run_id for char in "/\\:"):
        raise ValueError("Invalid frozen run identifier.")
    root=run.source_path.resolve()
    parent=Path(parent).resolve()
    if parent.is_relative_to(root):
        raise ValueError("Choose an export folder outside the frozen run.")
    directory=parent / f"enrichment-{uuid4().hex}"
    directory.mkdir()
    manifest={"module":run.module,"run_id":run.run_id,"snapshot":run.snapshot,"input_lineage":run.input_lineage,
              "status":"Failed","run_metadata":run.metadata,"exports":[],"recipe":title,
              "note":"Standard PichAnalysis rendering from frozen tables. Archived analysis and custom plotting code were not executed."}
    try:
        provenance=project.root/"scripts"/"runs"/f"{run.run_id}_{suffix}"/"parameters.json"
        original=json.loads(provenance.read_text(encoding="utf-8"))
        top_n=int(original["top-n"])
        if top_n<1:
            raise ValueError("The original top-N parameter is invalid.")
        tables={state:(root/f"{prefix}_{state}.csv").resolve() for state in ("all","significant")}
        if not all(path.is_relative_to(root) for path in tables.values()):
            raise ValueError("Frozen result tables must be inside the selected run.")
        manifest["source_tables"]={state:{"path":path.relative_to(root).as_posix(),"sha256":sha256(path)}
                                   for state,path in tables.items()}
        manifest["parameters"]=original
        manifest["parameters_sha256"]=sha256(provenance)
        script=r_script("17_regenerate_enrichment.R")
        manifest["regenerator_sha256"]=sha256(script)
        request=directory/"render_parameters.json"
        request.write_text(json.dumps({"label":label,"label_title":"Pathway" if label=="name" else label,
            "title":title,"fdr":fdr,"count":count,"total":total,"top_n":top_n,"output":str(directory),
            "bar":run.module!="mitocarta",**{state:str(path) for state,path in tables.items()}},
            ensure_ascii=False),encoding="utf-8")
        result=runtime.run(script,str(request),timeout=180)
        (directory/"render.log").write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
        manifest["exports"]=[{"file":path.name,"sha256":sha256(path)} for path in sorted(directory.iterdir())
                             if path.suffix in {".png",".pdf"}]
        if result.returncode or not manifest["exports"]:
            manifest["status"]="Partial" if manifest["exports"] else "Failed"
            raise RuntimeError("One or more figures could not be rendered. See render.log.")
        manifest["status"]="Complete"
    except Exception as error:
        manifest["error"]=str(error)
        raise RuntimeError(f"{error} (export log: {directory / 'figure_manifest.json'})") from error
    finally:
        (directory/"figure_manifest.json").write_text(json.dumps(manifest,indent=2,default=str)+"\n",encoding="utf-8")
    return directory
