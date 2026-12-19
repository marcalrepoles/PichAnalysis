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
    resolution_state: str = "Original KEGG identifier"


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
