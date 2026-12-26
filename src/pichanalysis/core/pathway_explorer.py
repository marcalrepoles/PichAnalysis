"""Local, snapshot-locked pathway models for the Pathway Explorer.

The module deliberately separates biological entities from KGML graphics.  It
does not contact KEGG and never infers structure from a pathway image.
"""
from __future__ import annotations

import hashlib
import json
import re
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any, Iterable

import pandas as pd

from .project import Project
from .reactome_interactive import parse_reactome_pair
from .pathway_resources import kegg_release, supplemental_paths


@dataclass(frozen=True)
class PathwayRef:
    source: str
    pathway_id: str
    organism_code: str
    tax_id: str
    snapshot_id: str
    project_context: str = ""
    experimental_context: dict[str, Any] = field(default_factory=dict)

    @property
    def key(self) -> str:
        return "|".join((self.source, self.pathway_id, self.organism_code,
                         self.tax_id, self.snapshot_id, self.project_context))


@dataclass(frozen=True)
class BiologicalEntity:
    entity_id: str
    original_identifier: str
    entity_type: str
    name: str = ""
    organism_code: str = ""
    mapped_identifiers: tuple[str, ...] = ()
    resolution_state: str = "Original source identifier"
    attributes: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class GraphicElement:
    graphic_id: str
    entry_id: str
    graphic_index: int
    label: str
    graphic_type: str
    x: float | None
    y: float | None
    width: float | None
    height: float | None
    coords: tuple[float, ...]
    entity_ids: tuple[str, ...]
    attributes: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class PathwayRelation:
    entry1: str
    entry2: str
    relation_type: str
    subtypes: tuple[tuple[str, str], ...]


@dataclass(frozen=True)
class PathwayReaction:
    reaction_id: str
    entry_id: str
    reaction_type: str
    substrates: tuple[str, ...]
    products: tuple[str, ...]
    attributes: dict[str, Any] = field(default_factory=dict)


@dataclass
class PathwayModel:
    reference: PathwayRef
    name: str
    title: str
    entities: list[BiologicalEntity]
    graphics: list[GraphicElement]
    relations: list[PathwayRelation]
    reactions: list[PathwayReaction]
    groups: dict[str, tuple[str, ...]]
    image_path: Path | None
    kgml_path: Path | None
    provenance: dict[str, Any]
    limitations: list[str]
    compartments: dict[str, str] = field(default_factory=dict)
    hierarchy: list[dict[str, str]] = field(default_factory=list)

    def entity_occurrences(self, entity_id: str) -> list[GraphicElement]:
        return [graphic for graphic in self.graphics if entity_id in graphic.entity_ids]


@dataclass(frozen=True)
class ExperimentalLayer:
    """Future overlay contract; never mutates the source pathway model."""
    layer_type: str
    context: dict[str, Any]
    entity_states: dict[str, dict[str, Any]]
    legend: dict[str, Any] = field(default_factory=dict)
    display_mode: str = "segments"
    independent_markers: dict[str, dict[str, Any]] = field(default_factory=dict)


def _local_name(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _children(node: ET.Element, name: str) -> list[ET.Element]:
    return [child for child in node if _local_name(child.tag) == name]


def _number(value: str | None) -> float | None:
    try:
        return float(value) if value not in (None, "") else None
    except ValueError:
        return None


def parse_kgml(data: bytes | str, reference: PathwayRef, *, image_path: Path | None = None,
               kgml_path: Path | None = None, provenance: dict[str, Any] | None = None) -> PathwayModel:
    try:
        root = ET.fromstring(data)
    except ET.ParseError as error:
        raise ValueError(f"Invalid KGML XML: {error}") from error
    if _local_name(root.tag) != "pathway":
        raise ValueError("KGML does not contain a pathway root element.")

    entities: dict[str, BiologicalEntity] = {}
    graphics: list[GraphicElement] = []
    groups: dict[str, tuple[str, ...]] = {}
    entry_entities: dict[str, tuple[str, ...]] = {}
    limitations: list[str] = []
    for entry in _children(root, "entry"):
        entry_id = entry.attrib.get("id", "")
        entry_type = entry.attrib.get("type", "other")
        identifiers = tuple(token for token in entry.attrib.get("name", "").split() if token)
        entity_ids = []
        for identifier in identifiers:
            entity_id = f"{entry_type}:{identifier}"
            if entity_id not in entities:
                entities[entity_id] = BiologicalEntity(
                    entity_id, identifier, entry_type, organism_code=reference.organism_code)
            entity_ids.append(entity_id)
        entry_entities[entry_id] = tuple(entity_ids)
        components = tuple(child.attrib.get("id", "") for child in _children(entry, "component")
                           if child.attrib.get("id"))
        if components:
            groups[entry_id] = components
        graphic_nodes = _children(entry, "graphics")
        for index, graphic in enumerate(graphic_nodes):
            coords = tuple(float(item) for item in graphic.attrib.get("coords", "").split(",")
                           if item.strip() and re.fullmatch(r"-?\d+(?:\.\d+)?", item.strip()))
            graphics.append(GraphicElement(
                f"{entry_id}:{index}", entry_id, index, graphic.attrib.get("name", ""),
                graphic.attrib.get("type", ""), _number(graphic.attrib.get("x")),
                _number(graphic.attrib.get("y")), _number(graphic.attrib.get("width")),
                _number(graphic.attrib.get("height")), coords, tuple(entity_ids)))
        if not graphic_nodes:
            limitations.append(f"Entry {entry_id} has no graphical coordinates.")

    relations = [PathwayRelation(
        node.attrib.get("entry1", ""), node.attrib.get("entry2", ""),
        node.attrib.get("type", ""), tuple((item.attrib.get("name", ""), item.attrib.get("value", ""))
                                           for item in _children(node, "subtype")))
        for node in _children(root, "relation")]
    reactions = [PathwayReaction(
        node.attrib.get("name", ""), node.attrib.get("id", ""), node.attrib.get("type", ""),
        tuple(item.attrib.get("name", "") for item in _children(node, "substrate")),
        tuple(item.attrib.get("name", "") for item in _children(node, "product")))
        for node in _children(root, "reaction")]
    if not graphics:
        limitations.append("KGML contains no graphical elements; interactive selection is unavailable.")
    return PathwayModel(reference, root.attrib.get("name", reference.pathway_id),
                        root.attrib.get("title", reference.pathway_id), list(entities.values()), graphics,
                        relations, reactions, groups, image_path, kgml_path, provenance or {}, limitations)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


class KEGGPathwayRepository:
    """Read-only access to one installed KEGG snapshot."""
    def __init__(self, database_manager, snapshot_id: str | None = None):
        self.manager = database_manager
        if snapshot_id:
            candidate = manager_snapshot_root(database_manager) / snapshot_id
            manifest = database_manager.manifest(candidate) if candidate.is_dir() else {}
            self.snapshot = candidate if candidate.is_dir() and str(manifest.get("status", "")) == "Ready" else None
        else:
            self.snapshot = database_manager.active_snapshot()
        self.manifest = database_manager.manifest(self.snapshot) if self.snapshot else {}

    @property
    def state(self) -> str:
        if not self.snapshot:
            return "KEGG database is not installed or the requested historical snapshot is unavailable."
        return "Ready"

    def catalog(self) -> pd.DataFrame:
        if not self.snapshot:
            return pd.DataFrame(columns=("pathway_id", "name", "organism_code", "tax_id", "category",
                                         "source", "version", "snapshot_id", "has_structure", "has_diagram"))
        path = self.snapshot / "tables" / "pathways.tsv"
        if not path.is_file():
            return pd.DataFrame()
        frame = pd.read_csv(path, sep="\t", dtype=str).fillna("")
        reference = frame.pathway_id.str.startswith(("map", "ko", "ec", "rn"))
        frame["tax_id"] = str(self.manifest.get("organism", {}).get("taxonomy_id", ""))
        frame.loc[reference,"tax_id"] = ""
        frame["category"] = frame.pathway_id.map(self._entry_category)
        frame["source"] = "KEGG"
        frame["version"] = self._version()
        frame["snapshot_id"] = self.snapshot.name
        frame["has_structure"] = frame.pathway_id.map(lambda value: (self.snapshot / "kgml" / f"{value}.xml").is_file())
        frame["has_diagram"] = frame.pathway_id.map(lambda value: (self.snapshot / "images" / f"{value}.png").is_file())
        supplements = self.snapshot / "supplemental_pathways"
        release = kegg_release(self.snapshot)
        if release and supplements.is_dir():
            for folder in supplements.iterdir():
                cached = supplemental_paths(self.snapshot, folder.name, release)
                selection = frame.pathway_id.eq(folder.name)
                if "pathway.xml" in cached:
                    frame.loc[selection, "has_structure"] = True
                if "image.png" in cached:
                    frame.loc[selection, "has_diagram"] = True
        frame["map_scope"] = reference.map({True:"reference",False:"organism-specific"})
        return frame

    def _version(self) -> str:
        for key in ("version", "release", "database_version"):
            if self.manifest.get(key):
                return str(self.manifest[key])
        info = self.snapshot / "metadata" / "kegg_info.txt" if self.snapshot else None
        if info and info.is_file():
            try:
                return info.read_text(encoding="utf-8").strip().splitlines()[0]
            except OSError:
                pass
        return "Unknown"

    def _entry_category(self, pathway_id: str) -> str:
        path = self.snapshot / "entries" / f"{pathway_id}.txt"
        if not path.is_file():
            return "Unknown"
        try:
            for line in path.read_text(encoding="utf-8").splitlines():
                if line.startswith("CLASS"):
                    return line[12:].strip() or "Unknown"
        except OSError:
            pass
        return "Unknown"

    def search(self, query: str = "", *, organism: str = "", category: str = "",
               exact: bool = False) -> pd.DataFrame:
        frame = self.catalog()
        if frame.empty:
            return frame
        if organism:
            frame = frame[frame.organism_code.eq(organism)]
        if category:
            frame = frame[frame.category.str.contains(category, case=False, regex=False)]
        query = query.strip()
        if not query:
            return frame.reset_index(drop=True)
        fields = frame.pathway_id.str.casefold().eq(query.casefold()) | frame.name.str.casefold().eq(query.casefold())
        if not exact:
            fields |= frame.pathway_id.str.contains(query, case=False, regex=False) | frame.name.str.contains(query, case=False, regex=False)
            fields |= frame.category.str.contains(query, case=False, regex=False)
        gene_path = self.snapshot / "tables" / "gene_to_pathway.tsv"
        genes_path = self.snapshot / "tables" / "genes.tsv"
        if gene_path.is_file() and genes_path.is_file():
            links = pd.read_csv(gene_path, sep="\t", dtype=str).fillna("")
            genes = pd.read_csv(genes_path, sep="\t", dtype=str).fillna("")
            gene_match = genes.apply(lambda column: column.str.contains(query, case=False, regex=False)).any(axis=1)
            wanted = set(links[links.gene_id.isin(genes.loc[gene_match, "gene_id"])].pathway_id)
            fields |= frame.pathway_id.isin(wanted)
        return frame[fields].reset_index(drop=True)

    def load(self, pathway_id: str) -> PathwayModel:
        catalog = self.catalog()
        row = catalog[catalog.pathway_id.eq(pathway_id)]
        if row.empty:
            raise LookupError(f"KEGG pathway {pathway_id} is not available in snapshot {self.snapshot.name if self.snapshot else 'unavailable'}.")
        item = row.iloc[0]
        kgml = self.snapshot / "kgml" / f"{pathway_id}.xml"
        image = self.snapshot / "images" / f"{pathway_id}.png"
        release = kegg_release(self.snapshot)
        supplementary = supplemental_paths(self.snapshot, pathway_id, release) if release else {}
        kgml = kgml if kgml.is_file() else supplementary.get("pathway.xml", kgml)
        image = image if image.is_file() else supplementary.get("image.png", image)
        reference = PathwayRef("KEGG", pathway_id, str(item.organism_code), str(item.tax_id), self.snapshot.name)
        files = []
        for path in (kgml, image, self.snapshot / "entries" / f"{pathway_id}.txt"):
            if path.is_file():
                files.append({"path": path.relative_to(self.snapshot).as_posix(), "sha256": _sha256(path)})
        provenance = {"source": "KEGG", "snapshot_id": self.snapshot.name, "version": str(item.version),
                      "organism_code": str(item.organism_code), "tax_id": str(item.tax_id),
                      "source_base_url": self.manifest.get("source_base_url", "Unknown"),
                      "license": self.manifest.get("license", "KEGG terms apply; redistribution is not implied"),
                      "obtained_at": self.manifest.get("completed_at", self.manifest.get("created_at", "Unknown")),
                      "files": files}
        if supplementary:
            provenance["supplemental_manifest"] = f"supplemental_pathways/{pathway_id}/manifest.json"
        if kgml.is_file():
            model = parse_kgml(kgml.read_bytes(), reference, image_path=image if image.is_file() else None,
                               kgml_path=kgml, provenance=provenance)
            model.title = str(item["name"]) or model.title
            model.entities = self._enrich_entities(model.entities)
            if not image.is_file():
                model.limitations.append("Official pathway diagram is unavailable in this snapshot.")
            elif not self._image_structure_compatible(image, model.graphics):
                model.provenance["image_structure_compatible"] = False
                model.limitations.append("The diagram dimensions are incompatible with the KGML coordinates; interactive overlays are disabled.")
            else:
                model.provenance["image_structure_compatible"] = True
            return model
        limitations = ["KGML structure is unavailable; the official image is shown as a static diagram."]
        return PathwayModel(reference, pathway_id, str(item["name"]), [], [], [], [], {},
                            image if image.is_file() else None, None, provenance, limitations)

    def _enrich_entities(self, entities: list[BiologicalEntity]) -> list[BiologicalEntity]:
        genes_path = self.snapshot / "tables" / "genes.tsv"
        genes = pd.read_csv(genes_path, sep="\t", dtype=str).fillna("") if genes_path.is_file() else pd.DataFrame()
        mappings: dict[str, set[str]] = {}
        for filename, column in (("kegg_to_ncbi_geneid.tsv", "ncbi_gene_id"),
                                 ("kegg_to_uniprot.tsv", "uniprot_accession")):
            path = self.snapshot / "tables" / filename
            if not path.is_file():
                continue
            frame = pd.read_csv(path, sep="\t", dtype=str).fillna("")
            for row in frame.to_dict("records"):
                value = str(row.get(column, ""))
                if value:
                    mappings.setdefault(str(row.get("kegg_gene_id", "")), set()).add(f"{column}:{value}")
        output = []
        organism_code = str(self.manifest.get("organism", {}).get("code", "hsa"))
        for entity in entities:
            identifier, name = entity.original_identifier, entity.name
            if not genes.empty and identifier.startswith(organism_code + ":"):
                match = genes[genes.kegg_gene_id.eq(identifier)]
                if not match.empty:
                    name = str(match.iloc[0].get("symbol", ""))
            resolved = mappings.get(identifier, set())
            output.append(replace(entity, name=name, mapped_identifiers=tuple(sorted(resolved)),
                                  resolution_state="Mapped by installed KEGG conversion tables" if resolved else entity.resolution_state))
        return output

    @staticmethod
    def _image_structure_compatible(image: Path, graphics: list[GraphicElement]) -> bool:
        try:
            header = image.read_bytes()[:24]
            if header[:8] != b"\x89PNG\r\n\x1a\n":
                return False
            width, height = int.from_bytes(header[16:20], "big"), int.from_bytes(header[20:24], "big")
        except OSError:
            return False
        for item in graphics:
            if None in (item.x, item.y, item.width, item.height):
                continue
            if (item.x - item.width / 2 < 0 or item.y - item.height / 2 < 0 or
                    item.x + item.width / 2 > width or item.y + item.height / 2 > height):
                return False
        return True


def manager_snapshot_root(manager) -> Path:
    return Path(manager.snapshots_root)


class ReactomePathwayRepository:
    """Read-only adapter for the flat files currently stored by ReactomeDatabase.

    These files describe pathways, hierarchy and reference identifier-to-pathway
    associations.  They do not describe Reactome PhysicalEntity instances or
    diagram coordinates, so this adapter never claims that they do.
    """
    def __init__(self, database_manager, snapshot_id: str | None = None):
        self.database = database_manager.reactome
        candidate = self.database.snapshots / snapshot_id if snapshot_id else self.database.active_snapshot()
        manifest = self.database.manifest(candidate) if candidate else {}
        self.snapshot = candidate if candidate and candidate.is_dir() and str(manifest.get("status", "")) == "Ready" else None
        self.manifest = manifest if self.snapshot else {}

    @property
    def state(self) -> str:
        if not self.snapshot:
            return "Reactome database is not installed or the requested historical snapshot is unavailable."
        return "Ready"

    def _raw(self, name: str) -> Path:
        return self.snapshot / "raw" / name

    def _table(self, name: str, columns: tuple[str, ...]) -> pd.DataFrame:
        path = self._raw(name)
        if not path.is_file():return pd.DataFrame(columns=columns)
        return pd.read_csv(path, sep="\t", header=None, names=columns, dtype=str,
                           usecols=range(len(columns)), on_bad_lines="skip").fillna("")

    def _diagram_index(self) -> dict[str, str]:
        path = self.snapshot / "diagram_index.csv" if self.snapshot else None
        if not path or not path.is_file():return {}
        try:
            frame=pd.read_csv(path,dtype=str).fillna("")
            return dict(zip(frame.Reactome_ID.str.upper(),frame.relative_path))
        except (OSError,ValueError,AttributeError):return {}

    def _diagram_path(self, stable_id: str) -> Path | None:
        relative=self._diagram_index().get(stable_id.upper())
        if not relative:return None
        root=(self.snapshot/"diagrams").resolve();path=(root/relative).resolve()
        return path if path.is_file() and root in path.parents else None

    def catalog(self) -> pd.DataFrame:
        columns=("stable_id","name","species")
        pathways=self._table("ReactomePathways.txt",columns)
        pathways=pathways[pathways.species.eq("Homo sapiens")].copy()
        if pathways.empty:
            return pd.DataFrame(columns=("pathway_id","name","organism_code","tax_id","category","source","version","snapshot_id","has_structure","has_diagram","map_scope","inference_status"))
        relations=self._table("ReactomePathwaysRelation.txt",("parent","child"))
        names=dict(zip(pathways.stable_id,pathways.name));parents={}
        for row in relations.to_dict("records"):
            if row["child"] in names and row["parent"] in names:parents.setdefault(row["child"],[]).append(names[row["parent"]])
        pathways["pathway_id"]=pathways.stable_id;pathways["organism_code"]="R-HSA";pathways["tax_id"]=str(self.manifest.get("tax_id","9606"));pathways["category"]=pathways.stable_id.map(lambda value:"; ".join(parents.get(value,[])) or "Top-level or unavailable")
        pathways["source"]="Reactome";pathways["version"]=str(self.manifest.get("release_version") or "Unknown");pathways["snapshot_id"]=self.snapshot.name;interactive=set(self.database.interactive_index(self.snapshot));pathways["has_structure"]=pathways.stable_id.str.upper().isin(interactive);index=self._diagram_index();pathways["has_diagram"]=pathways.stable_id.str.upper().isin(index)|pathways["has_structure"];pathways["map_scope"]="curated pathway database";pathways["inference_status"]="Not documented by installed flat files"
        supplements=self.snapshot/"supplemental_pathways"
        if supplements.is_dir():
            for folder in supplements.iterdir():
                cached=supplemental_paths(self.snapshot,folder.name,str(self.manifest.get("release_version") or ""))
                if {"layout.json","graph.json"} <= cached.keys():
                    pathways.loc[pathways.stable_id.eq(folder.name),["has_structure","has_diagram"]]=True
        return pathways[["pathway_id","name","organism_code","tax_id","category","source","version","snapshot_id","has_structure","has_diagram","map_scope","inference_status"]]

    def search(self,query="",*,organism="",category="",exact=False)->pd.DataFrame:
        frame=self.catalog()
        if frame.empty:return frame
        if organism:frame=frame[frame.organism_code.eq(organism)]
        if category:frame=frame[frame.category.str.contains(category,case=False,regex=False)]
        query=query.strip()
        if not query:return frame.reset_index(drop=True)
        mask=frame.pathway_id.str.casefold().eq(query.casefold())|frame.name.str.casefold().eq(query.casefold())
        if not exact:mask|=frame.pathway_id.str.contains(query,case=False,regex=False)|frame.name.str.contains(query,case=False,regex=False)|frame.category.str.contains(query,case=False,regex=False)
        wanted=set()
        for filename,columns in (("UniProt2Reactome.txt",("identifier","pathway_id","name","evidence","species")),("NCBI2Reactome.txt",("identifier","pathway_id","name","evidence","species"))):
            mapping=self._table(filename,columns);matching=mapping.apply(lambda column:column.str.contains(query,case=False,regex=False)).any(axis=1);wanted.update(mapping.loc[matching,"pathway_id"])
        return frame[mask|frame.pathway_id.isin(wanted)].reset_index(drop=True)

    def load(self,pathway_id:str)->PathwayModel:
        rows=self.catalog();rows=rows[rows.pathway_id.eq(pathway_id)]
        if rows.empty:raise LookupError(f"Reactome pathway {pathway_id} is not available in snapshot {self.snapshot.name if self.snapshot else 'unavailable'}.")
        row=rows.iloc[0];entities=[]
        definitions=(("UniProt2Reactome.txt","UniProt"),("NCBI2Reactome.txt","NCBI Gene"))
        for filename,kind in definitions:
            mapping=self._table(filename,("identifier","pathway_id","name","evidence","species"));mapping=mapping[(mapping.pathway_id.eq(pathway_id))&(mapping.species.eq("Homo sapiens"))]
            for index,item in enumerate(mapping.to_dict("records")):
                identifier=item["identifier"];entities.append(BiologicalEntity(f"reference-association:{kind}:{identifier}:{index}",identifier,"ReferenceEntityAssociation",item["name"],"R-HSA",(f"{kind}:{identifier}",),"Reference identifier associated with pathway; no PhysicalEntity identity is installed",{"stable_id":"","reference_database":kind,"reference_identifier":identifier,"uniprot_accession":identifier if kind=="UniProt" else "","isoform":identifier if kind=="UniProt" and "-" in identifier else "","evidence":item["evidence"],"species":item["species"],"provenance_file":filename}))
        relations=self._table("ReactomePathwaysRelation.txt",("parent","child"));catalog=self.catalog();names=dict(zip(catalog.pathway_id,catalog.name));hierarchy=[]
        for item in relations.to_dict("records"):
            if item["parent"]==pathway_id and item["child"] in names:hierarchy.append({"relationship":"child pathway","stable_id":item["child"],"name":names[item["child"]]})
            elif item["child"]==pathway_id and item["parent"] in names:hierarchy.append({"relationship":"parent pathway","stable_id":item["parent"],"name":names[item["parent"]]})
        image=self._diagram_path(pathway_id);files=[]
        manifest_files={item.get("filename"):item for item in self.manifest.get("files",[])}
        for filename in ("ReactomePathways.txt","ReactomePathwaysRelation.txt","UniProt2Reactome.txt","NCBI2Reactome.txt","humanPathwaysWithDiagrams.txt","pathway2summation.txt"):
            path=self._raw(filename);info=manifest_files.get(filename,{})
            if path.is_file():files.append({"path":path.relative_to(self.snapshot).as_posix(),"sha256":info.get("sha256") or _sha256(path)})
        if image:files.append({"path":image.relative_to(self.snapshot).as_posix(),"sha256":_sha256(image)})
        summaries=self._table("pathway2summation.txt",("pathway_id","summary"));summary="; ".join(summaries.loc[summaries.pathway_id.eq(pathway_id),"summary"].tolist())
        diagram_info=self.manifest.get("components",{}).get("diagrams",{});provenance={"source":"Reactome","version":str(row.version),"snapshot_id":self.snapshot.name,"organism":"Homo sapiens","tax_id":str(row.tax_id),"license":"Data: CC0; pathway diagrams: CC BY 4.0","obtained_at":self.manifest.get("retrieved_at",self.manifest.get("download_completed_at","Unknown")),"files":files,"summary":summary,"structure_origin":"Reactome flat mapping and hierarchy files","diagram_origin":diagram_info.get("source_url",diagram_info.get("source","Unknown")),"image_structure_compatible":False}
        interactive=self.database.interactive_paths(pathway_id,self.snapshot)
        if not interactive:
            pair=supplemental_paths(self.snapshot,pathway_id,str(row.version))
            if "layout.json" in pair and "graph.json" in pair:
                interactive=(pair["layout.json"],pair["graph.json"])
                provenance["supplemental_manifest"]=f"supplemental_pathways/{pathway_id}/manifest.json"
        if interactive:
            native=parse_reactome_pair(interactive[0].read_bytes(),interactive[1].read_bytes(),pathway_id);entity_by_db={}
            for node in native.graph_nodes:
                entity_id=f"reactome:{node.db_id}";entity_by_db[node.db_id]=entity_id
                attributes={"stable_id":node.stable_id,"reference_identifier":node.identifier or node.standard_identifier,"uniprot_accession":node.identifier if node.schema_class in {"EntityWithAccessionedSequence","Protein"} else "","isoform":node.identifier if "-" in node.identifier else "","parents":"; ".join(node.parents),"children":"; ".join(node.children),"gene_names":"; ".join(node.gene_names),"provenance_file":interactive[1].name}
                entities.append(BiologicalEntity(entity_id,node.stable_id or node.db_id,node.schema_class,node.display_name,"R-HSA",tuple(x for x in (node.identifier,node.standard_identifier) if x),"Reactome native graph entity",attributes))
            graphics=[]
            for item in (*native.compartments,*native.nodes,*native.edges,*native.notes,*native.links,*native.shadows):
                width=(item.max_x-item.min_x) if item.max_x is not None and item.min_x is not None else None;height=(item.max_y-item.min_y) if item.max_y is not None and item.min_y is not None else None;x=(item.min_x+item.max_x)/2 if width is not None else None;y=(item.min_y+item.max_y)/2 if height is not None else None
                associated=[]
                for node in native.graph_nodes:
                    if (item.object_id in node.diagram_ids or (item.reactome_id and item.reactome_id == node.db_id)) and node.db_id in entity_by_db:associated.append(entity_by_db[node.db_id])
                graphics.append(GraphicElement(item.object_id,item.reactome_id,0,item.display_name,item.object_type,x,y,width,height,(),tuple(associated),item.raw))
            reactions=[PathwayReaction(event.stable_id or event.db_id,event.db_id,event.schema_class,event.inputs,event.outputs,{"catalysts":event.catalysts,"activators":event.activators,"inhibitors":event.inhibitors,"requirements":event.requirements,"preceding":event.preceding,"following":event.following,"diagram_ids":event.diagram_ids,"raw":event.raw}) for event in native.graph_events]
            compartments={item.object_id:item.display_name for item in native.compartments};provenance["interactive_resources"]={"layout":interactive[0].relative_to(self.snapshot).as_posix(),"graph":interactive[1].relative_to(self.snapshot).as_posix(),"release":str(row.version)};provenance["native_bounds"]=native.bounds;provenance["image_structure_compatible"]=True
            limitations=list(native.limitations)+["Native diagram graph files do not contain all attributes of the full Reactome data model; absent modifications, evidence or references remain unavailable."]
        else:
            graphics=[];reactions=[];compartments={};limitations=["Installed Reactome flat files do not contain PhysicalEntity instances, reactions, complexes, sets, compartments, modifications or graphical coordinates.","Reference identifier associations must not be interpreted as physical entities or reaction participants.","The local Reactome PNG is static because no matching diagram structure is installed and version-level diagram/structure compatibility cannot be established."]
            if not image:limitations.append("Official Reactome diagram is unavailable in this snapshot.")
        reference=PathwayRef("Reactome",pathway_id,"R-HSA",str(row.tax_id),self.snapshot.name)
        return PathwayModel(reference,pathway_id,str(row["name"]),entities,graphics,[],reactions,{},image,interactive[0] if interactive else None,provenance,limitations,compartments=compartments,hierarchy=hierarchy)


def state_path(project: Project) -> Path:
    return project.root / "annotations" / "pathway_explorer_state.json"


def save_navigation_state(project: Project, open_refs: Iterable[PathwayRef], selected_key: str,
                          history: Iterable[PathwayRef], history_index: int) -> None:
    path = state_path(project); path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"schema_version": 1, "open_tabs": [asdict(item) for item in open_refs],
               "selected_key": selected_key, "history": [asdict(item) for item in history],
               "history_index": history_index}
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    temporary.replace(path)


def load_navigation_state(project: Project) -> dict[str, Any]:
    try:
        payload = json.loads(state_path(project).read_text(encoding="utf-8"))
        return payload if payload.get("schema_version") == 1 else {}
    except (OSError, ValueError, json.JSONDecodeError):
        return {}
