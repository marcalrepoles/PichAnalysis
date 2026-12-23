"""Versioned Reactome native diagram JSON resources and parsers."""
from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


INTERACTIVE_LICENSE = "Reactome data: CC0; pathway diagrams and graphics: CC BY 4.0"
INTERACTIVE_URL = "https://reactome.org/download/{release}/diagram/{filename}"


class ReactomeInteractiveError(RuntimeError): pass
class ReactomeInteractiveCancelled(ReactomeInteractiveError): pass


def sha256(path: Path) -> str:
    digest=hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024*1024),b""):digest.update(chunk)
    return digest.hexdigest()


@dataclass(frozen=True)
class ReactomeLayoutObject:
    object_id: str; reactome_id: str; object_type: str; display_name: str
    min_x: float|None; min_y: float|None; max_x: float|None; max_y: float|None
    raw: dict[str,Any]=field(default_factory=dict)


@dataclass(frozen=True)
class ReactomeGraphNode:
    db_id: str; stable_id: str; schema_class: str; display_name: str
    identifier: str; standard_identifier: str; gene_names: tuple[str,...]
    parents: tuple[str,...]; children: tuple[str,...]; diagram_ids: tuple[str,...]
    species_id: str; raw: dict[str,Any]=field(default_factory=dict)


@dataclass(frozen=True)
class ReactomeGraphEvent:
    db_id: str; stable_id: str; schema_class: str; display_name: str
    inputs: tuple[str,...]; outputs: tuple[str,...]; catalysts: tuple[str,...]
    activators: tuple[str,...]; inhibitors: tuple[str,...]; requirements: tuple[str,...]
    preceding: tuple[str,...]; following: tuple[str,...]; diagram_ids: tuple[str,...]
    species_id: str; raw: dict[str,Any]=field(default_factory=dict)


@dataclass
class ReactomeInteractiveModel:
    stable_id:str; db_id:str; display_name:str; species_name:str
    nodes:list[ReactomeLayoutObject]; edges:list[ReactomeLayoutObject]
    compartments:list[ReactomeLayoutObject]; notes:list[ReactomeLayoutObject]
    links:list[ReactomeLayoutObject]; shadows:list[ReactomeLayoutObject]
    graph_nodes:list[ReactomeGraphNode]; graph_events:list[ReactomeGraphEvent]
    subpathways:list[dict[str,Any]]; bounds:tuple[float,float,float,float]
    limitations:list[str]; raw_layout:dict[str,Any]; raw_graph:dict[str,Any]


def _number(value):
    try:return float(value)
    except (TypeError,ValueError):return None
def _ids(value):return tuple(str(item) for item in (value or ()))
def _layout_object(item,kind):
    return ReactomeLayoutObject(str(item.get("id","")),str(item.get("reactomeId","")),kind,
        str(item.get("displayName","")),_number(item.get("minX")),_number(item.get("minY")),
        _number(item.get("maxX")),_number(item.get("maxY")),dict(item))


def parse_reactome_pair(layout_data:bytes|str,graph_data:bytes|str,expected_stable_id:str="")->ReactomeInteractiveModel:
    try:
        layout=json.loads(layout_data);graph=json.loads(graph_data)
    except (json.JSONDecodeError,UnicodeDecodeError) as error:raise ReactomeInteractiveError(f"Invalid Reactome diagram JSON: {error}") from error
    layout_id=str(layout.get("stableId",""));graph_id=str(graph.get("stId",""))
    if not layout_id or layout_id!=graph_id or (expected_stable_id and layout_id!=expected_stable_id):raise ReactomeInteractiveError(f"Reactome layout/graph Stable ID mismatch: {layout_id or 'missing'} / {graph_id or 'missing'}.")
    objects={kind:[_layout_object(item,kind[:-1]) for item in layout.get(kind,[]) if isinstance(item,dict)] for kind in ("nodes","edges","compartments","notes","links","shadows")}
    graph_nodes=[]
    for item in graph.get("nodes",[]):
        graph_nodes.append(ReactomeGraphNode(str(item.get("dbId","")),str(item.get("stId","")),str(item.get("schemaClass","")),str(item.get("displayName","")),str(item.get("identifier","")),str(item.get("standardIdentifier","")),_ids(item.get("geneNames")),_ids(item.get("parents")),_ids(item.get("children")),_ids(item.get("diagramIds")),str(item.get("speciesId",item.get("speciesID",""))),dict(item)))
    graph_events=[]
    for item in graph.get("edges",[]):
        graph_events.append(ReactomeGraphEvent(str(item.get("dbId","")),str(item.get("stId","")),str(item.get("schemaClass","")),str(item.get("displayName","")),_ids(item.get("inputs")),_ids(item.get("outputs")),_ids(item.get("catalysts")),_ids(item.get("activators")),_ids(item.get("inhibitors")),_ids(item.get("requirements")),_ids(item.get("preceding")),_ids(item.get("following")),_ids(item.get("diagramIds")),str(item.get("speciesId",item.get("speciesID",""))),dict(item)))
    diagram_ids={item.object_id for kind in objects.values() for item in kind if item.object_id}
    referenced={item for node in graph_nodes for item in node.diagram_ids}|{item for event in graph_events for item in event.diagram_ids}
    limitations=[]
    if referenced-diagram_ids:limitations.append(f"{len(referenced-diagram_ids)} graph diagram identifier(s) have no layout object.")
    duplicate_ids=[item for item in diagram_ids if sum(obj.object_id==item for kind in objects.values() for obj in kind)>1]
    if duplicate_ids:limitations.append(f"{len(set(duplicate_ids))} duplicate layout identifier(s) were found.")
    return ReactomeInteractiveModel(layout_id,str(layout.get("dbId",graph.get("dbId",""))),str(layout.get("displayName","")),str(graph.get("speciesName","")),objects["nodes"],objects["edges"],objects["compartments"],objects["notes"],objects["links"],objects["shadows"],graph_nodes,graph_events,list(graph.get("subpathways",[])),(_number(layout.get("minX")) or 0,_number(layout.get("minY")) or 0,_number(layout.get("maxX")) or 0,_number(layout.get("maxY")) or 0),limitations,layout,graph)


def validate_pair(layout:Path,graph:Path,stable_id:str):
    model=parse_reactome_pair(layout.read_bytes(),graph.read_bytes(),stable_id)
    if not model.nodes and not model.edges:raise ReactomeInteractiveError(f"Reactome diagram {stable_id} contains no layout nodes or edges.")
    return model
