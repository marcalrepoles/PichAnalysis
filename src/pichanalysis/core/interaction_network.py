"""Offline, evidence-preserving interaction networks from installed snapshots."""
from __future__ import annotations
import csv, hashlib, json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from xml.etree.ElementTree import Element, SubElement, ElementTree
from .pathway_explorer import BiologicalEntity,PathwayModel,PathwayRef
from .pathway_overlays import build_layer


class NetworkLimitExceeded(RuntimeError):
    def __init__(self,nodes,edges,max_nodes,max_edges):
        super().__init__(f"Expansion would produce {nodes} nodes and {edges} interactions; configured limits are {max_nodes} and {max_edges}. No network was truncated.")
        self.nodes=nodes;self.edges=edges


@dataclass
class NetworkNode:
    node_id:str; tax_id:str; label:str=""; identifiers:dict=field(default_factory=dict)
    roles:set[str]=field(default_factory=set); experimental:dict=field(default_factory=dict); provenance:dict=field(default_factory=dict)


@dataclass
class NetworkEvidence:
    source:str; interaction_type:str; source_version:str="Unknown"; score:str=""; method:str=""; publication:str=""; organism:str=""; record:dict=field(default_factory=dict)


@dataclass
class NetworkEdge:
    node_a:str;node_b:str;evidence:list[NetworkEvidence]=field(default_factory=list)


@dataclass
class InteractionNetwork:
    nodes:dict[str,NetworkNode]=field(default_factory=dict);edges:dict[str,NetworkEdge]=field(default_factory=dict);context:dict=field(default_factory=dict)
    @staticmethod
    def edge_key(a,b):return "|".join(sorted((a,b)))
    def add_edge(self,a,b,evidence):
        key=self.edge_key(a,b);edge=self.edges.setdefault(key,NetworkEdge(*sorted((a,b))))
        signature=lambda item:(item.source,item.interaction_type,item.source_version,item.score,item.method,item.publication,json.dumps(item.record,sort_keys=True,default=str))
        if signature(evidence) not in {signature(item) for item in edge.evidence}:edge.evidence.append(evidence)


class InteractionNetworkBuilder:
    def __init__(self,manager,max_nodes=500,max_edges=2000):self.manager=manager;self.max_nodes=max_nodes;self.max_edges=max_edges
    def build(self,seeds,tax_id="9606",sources=("string_physical","string_functional","biogrid_physical","biogrid_genetic"),min_string_score=0):
        network=InteractionNetwork(context={"tax_id":str(tax_id),"sources":list(sources),"min_string_score":int(min_string_score),"snapshots":{}})
        for seed in dict.fromkeys(str(x).strip() for x in seeds if str(x).strip()):
            network.nodes[seed]=NetworkNode(seed,str(tax_id),seed,{"input":seed},{"seed"})
        self.expand(network,list(network.nodes),sources,min_string_score);return network
    def expand(self,network,node_ids,sources,min_string_score=0):
        candidate_nodes={key:value for key,value in network.nodes.items()};candidate_edges={key:NetworkEdge(value.node_a,value.node_b,list(value.evidence)) for key,value in network.edges.items()}
        temp=InteractionNetwork(candidate_nodes,candidate_edges,network.context)
        string=self.manager.string;sm=string.manifest();network.context["snapshots"]["STRING"]={"snapshot":string.active_snapshot().name if string.active_snapshot() else "Unavailable","version":sm.get("string_version","Unknown")}
        for identifier in node_ids:
            lookup=string.lookup_uniprot(identifier) if not identifier.startswith("9606.") else {"candidate_string_ids":[identifier],"mapping_status":"mapped_unique"}
            if lookup.get("mapping_status")=="ambiguous":temp.nodes[identifier].roles.add("ambiguous")
            for sid in lookup.get("candidate_string_ids",[]):
                for kind in ("physical","functional"):
                    if f"string_{kind}" not in sources:continue
                    for row in string.get_neighbors(sid,kind,min_string_score):
                        other=row["protein_b"] if row["protein_a"]==sid else row["protein_a"];protein=string.get_protein(other) or {}
                        temp.nodes.setdefault(other,NetworkNode(other,str(network.context["tax_id"]),protein.get("preferred_name",other),{"string":other},{"external"},{},{"STRING":sm.get("string_version","Unknown")}))
                        evtype="STRING physical interaction" if kind=="physical" else "STRING functional association"
                        endpoint=sid if sid in temp.nodes else identifier
                        temp.add_edge(endpoint,other,NetworkEvidence("STRING",evtype,sm.get("string_version","Unknown"),str(row.get("combined_score","")),record=dict(row)))
                        if str(row.get("coexpression",0)) not in {"","0"}:temp.add_edge(endpoint,other,NetworkEvidence("STRING","STRING coexpression evidence",sm.get("string_version","Unknown"),str(row.get("coexpression","")),record=dict(row)))
        bg=self.manager.biogrid;bm=bg.manifest();network.context["snapshots"]["BioGRID"]={"snapshot":bg.active_snapshot().name if bg.active_snapshot() else "Unavailable","version":bm.get("version","Unknown")}
        for identifier in node_ids:
            for row in bg.query(identifier,taxonomy_id=network.context["tax_id"]):
                kind=row["interaction_type"]
                if f"biogrid_{kind}" not in sources:continue
                side="a" if identifier in {row.get("biogrid_a"),row.get("entrez_a"),row.get("symbol_a"),row.get("swissprot_a")} else "b";other="b" if side=="a" else "a";oid=row.get(f"swissprot_{other}") or row.get(f"symbol_{other}") or row.get(f"biogrid_{other}")
                temp.nodes.setdefault(oid,NetworkNode(oid,row.get(f"tax_id_{other}",""),row.get(f"symbol_{other}",oid),{"biogrid":row.get(f"biogrid_{other}",""),"uniprot":row.get(f"swissprot_{other}","")},{"external"},{},{"BioGRID":bm.get("version","Unknown")}))
                temp.add_edge(identifier,oid,NetworkEvidence("BioGRID",f"BioGRID {kind} interaction",bm.get("version","Unknown"),row.get("score",""),row.get("experimental_system",""),row.get("publication",""),row.get(f"organism_{other}",""),dict(row)))
        if len(temp.nodes)>self.max_nodes or len(temp.edges)>self.max_edges:raise NetworkLimitExceeded(len(temp.nodes),len(temp.edges),self.max_nodes,self.max_edges)
        network.nodes=temp.nodes;network.edges=temp.edges


def export_network(network:InteractionNetwork,destination:Path):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=False)
    with (destination/"nodes.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=("node_id","tax_id","label","identifiers","roles","experimental","provenance"));writer.writeheader()
        for node in network.nodes.values():writer.writerow({**asdict(node),"identifiers":json.dumps(node.identifiers),"roles":";".join(sorted(node.roles)),"experimental":json.dumps(node.experimental),"provenance":json.dumps(node.provenance)})
    evidence=[]
    with (destination/"interactions.csv").open("w",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=("node_a","node_b","evidence_count","sources","types"));writer.writeheader()
        for edge in network.edges.values():
            writer.writerow({"node_a":edge.node_a,"node_b":edge.node_b,"evidence_count":len(edge.evidence),"sources":";".join(sorted({x.source for x in edge.evidence})),"types":";".join(sorted({x.interaction_type for x in edge.evidence}))})
            evidence.extend({"node_a":edge.node_a,"node_b":edge.node_b,**asdict(item),"record":json.dumps(item.record)} for item in edge.evidence)
    if evidence:
        with (destination/"evidence.csv").open("w",newline="",encoding="utf-8") as stream:writer=csv.DictWriter(stream,fieldnames=evidence[0]);writer.writeheader();writer.writerows(evidence)
    graphml=Element("graphml",xmlns="http://graphml.graphdrawing.org/xmlns");graph=SubElement(graphml,"graph",edgedefault="undirected")
    for node in network.nodes.values():SubElement(graph,"node",id=node.node_id)
    for index,edge in enumerate(network.edges.values()):SubElement(graph,"edge",id=f"e{index}",source=edge.node_a,target=edge.node_b)
    ElementTree(graphml).write(destination/"network.graphml",encoding="utf-8",xml_declaration=True)
    (destination/"provenance.json").write_text(json.dumps(network.context,indent=2)+"\n",encoding="utf-8");return destination


def apply_experimental_overlay(network,frame,source):
    entities=[]
    for node in network.nodes.values():
        mapped=tuple(f"{key}:{value}" for key,value in node.identifiers.items() if value)
        entity_type="ambiguous" if "ambiguous" in node.roles else "protein"
        entities.append(BiologicalEntity(node.node_id,node.node_id,entity_type,node.label,"",mapped,"Interaction-network identity",node.identifiers))
    model=PathwayModel(PathwayRef("Interaction Network","network","",network.context.get("tax_id",""),"local"),"network","Interaction Network",entities,[],[],[],{},None,None,{},[])
    layer=build_layer(model,frame,source)
    for node_id,state in layer.entity_states.items():network.nodes[node_id].experimental[source.layer_type]=state
    network.context.setdefault("experimental_overlays",[]).append({"type":source.layer_type,"run_id":source.run_id,"project":source.project,"table":source.table,"legend":layer.legend})
    return layer
