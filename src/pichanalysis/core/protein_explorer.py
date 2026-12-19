from __future__ import annotations

import json
import re
import sqlite3
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Iterable

import pandas as pd

from .differential_analysis import list_runs as list_differential_runs, load_run as load_differential_run
from .experiment_comparison import list_runs as list_comparison_runs, load_run as load_comparison_run
from .presence_analysis import list_presence_runs, quantitative_columns
from .mapping_analysis import cache_path
from .project import Project


IDENTIFIER_COLUMNS = (
    "gene_symbol", "gene_name", "protein_name", "uniprot_accession",
    "refseq_protein_id", "ncbi_gene_id", "ensembl_gene_id",
    "ensembl_protein_id", "ensembl_gene_ids", "ensembl_protein_ids",
    "refseq_ids", "synonyms", "aliases", "original_id", "input_id",
)


def _values(value: Any) -> tuple[str, ...]:
    if value is None or pd.isna(value):
        return ()
    return tuple(dict.fromkeys(part.strip() for part in re.split(r"[;|,]", str(value)) if part.strip()))


@dataclass(frozen=True)
class BiologicalIdentity:
    key: str
    entity_type: str
    resolution_state: str
    tax_id: str
    organism: str
    source_row: str
    dataset: str
    identifiers: dict[str, tuple[str, ...]] = field(default_factory=dict)
    mapping_source: str = "PichAnalysis mapping catalog"
    description: str = ""
    context: dict[str, Any] = field(default_factory=dict)

    @property
    def display_name(self) -> str:
        for column in ("protein_name", "gene_name", "gene_symbol", "uniprot_accession", "string_protein_id", "biogrid_id", "original_id"):
            if self.identifiers.get(column):
                return self.identifiers[column][0]
        return "Unresolved entity"

    def to_dict(self) -> dict[str, Any]:
        result = asdict(self)
        result["identifiers"] = {key: list(values) for key, values in self.identifiers.items()}
        return result

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "BiologicalIdentity":
        data = dict(value)
        data["identifiers"] = {key: tuple(items) for key, items in data.get("identifiers", {}).items()}
        return cls(**data)


@dataclass(frozen=True)
class SearchHit:
    identity: BiologicalIdentity
    match_type: str
    matched_field: str
    matched_value: str
    experimental_data: bool


def _entity_type(row: pd.Series, identifiers: dict[str, tuple[str, ...]]) -> str:
    explicit = str(row.get("entity_type", row.get("feature_type", ""))).strip().lower().replace(" ", "_")
    if explicit in {"gene", "protein", "isoform", "protein_group", "experimental_feature", "unresolved", "ambiguous"}:
        return explicit
    status = str(row.get("mapping_status", "")).lower()
    if "ambiguous" in status:
        return "ambiguous"
    proteins = identifiers.get("uniprot_accession", ())
    if len(proteins) > 1:
        return "protein_group"
    if proteins and "-" in proteins[0]:
        return "isoform"
    if (proteins or identifiers.get("refseq_protein_id") or identifiers.get("refseq_ids") or
            identifiers.get("ensembl_protein_id") or identifiers.get("ensembl_protein_ids")):
        return "protein"
    if (identifiers.get("ncbi_gene_id") or identifiers.get("ensembl_gene_id") or
            identifiers.get("ensembl_gene_ids") or identifiers.get("gene_symbol")):
        return "gene"
    if "unmapped" in status or "unresolved" in status:
        return "unresolved"
    return "experimental_feature"


class ProteinExplorerService:
    """Read-only access to project identities and frozen experimental results."""

    def __init__(self, project: Project, identification_index: Path | None = None):
        self.project = project
        self.identification_index = Path(identification_index) if identification_index else cache_path()
        self._identities: tuple[BiologicalIdentity, ...] | None = None

    def identities(self) -> tuple[BiologicalIdentity, ...]:
        if self._identities is not None:
            return self._identities
        path = self.project.root / "mapping/tables/protein_catalog.csv"
        if not path.is_file():
            self._identities = ()
            return self._identities
        catalog = pd.read_csv(path, dtype=str, keep_default_na=False)
        result = []
        tax_id = str(self.project.config.get("organism_tax_id") or "")
        organism = str(self.project.config.get("organism_name") or "")
        dataset = str(self.project.config.get("input", {}).get("dataset_name") or
                      self.project.config.get("dataset", {}).get("name") or self.project.name)
        source_column = catalog["source_row"].astype(str) if "source_row" in catalog else pd.Series(
            [str(index + 1) for index in range(len(catalog))], index=catalog.index)
        for source_row, group in catalog.groupby(source_column, sort=False):
            row = group.iloc[0]
            identifiers = {}
            for column in IDENTIFIER_COLUMNS:
                raw_values = group[column].tolist() if column in group else []
                if column in {"original_id", "input_id"}:
                    values = tuple(dict.fromkeys(str(raw).strip() for raw in raw_values if str(raw).strip()))
                else:
                    values = tuple(dict.fromkeys(item for raw in raw_values for item in _values(raw)))
                if values:
                    identifiers[column] = values
            row_tax = str(row.get("tax_id", row.get("taxonomy_id", tax_id))).strip()
            row_organism = str(row.get("organism", organism)).strip()
            source_row = str(source_row).strip()
            entity_type = _entity_type(row, identifiers)
            statuses = tuple(dict.fromkeys(str(value) for value in group.get("mapping_status", pd.Series(["available"]))))
            status = "; ".join(statuses) or "available"
            original_cell = str(row.get("original_cell", ""))
            is_group = len(group) > 1 or bool(re.search(r"[;|,]", original_cell))
            if is_group and entity_type != "ambiguous":
                entity_type = "protein_group"
            canonical = next(iter(identifiers.get("uniprot_accession", ()) or
                                  identifiers.get("ensembl_protein_id", ()) or identifiers.get("ensembl_protein_ids", ()) or
                                  identifiers.get("ncbi_gene_id", ()) or
                                  identifiers.get("ensembl_gene_id", ()) or identifiers.get("ensembl_gene_ids", ()) or
                                  identifiers.get("original_id", ()) or (source_row,)))
            # Source row remains part of feature/group/ambiguous identity: their data cannot
            # safely be assigned to another row sharing a textual identifier.
            context = source_row if entity_type in {"protein_group", "experimental_feature", "unresolved", "ambiguous"} else ""
            key = "|".join((row_tax, entity_type, canonical.casefold(), context))
            result.append(BiologicalIdentity(key, entity_type, status, row_tax, row_organism,
                source_row, dataset, identifiers,
                str(row.get("mapping_source", row.get("source", "PichAnalysis mapping catalog"))),
                str(row.get("description", ""))))
        self._identities = tuple(result)
        return self._identities

    def search(self, query: str, *, entity_type: str = "", tax_id: str = "",
               source: str = "") -> list[SearchHit]:
        needle = query.strip().casefold()
        if not needle:
            return []
        hits = []
        for identity in self.identities():
            if entity_type and identity.entity_type != entity_type:
                continue
            if tax_id and identity.tax_id != tax_id:
                continue
            if source and source.casefold() not in identity.mapping_source.casefold():
                continue
            matches = [(column, value) for column, values in identity.identifiers.items()
                       for value in values if needle in value.casefold()]
            if not matches:
                continue
            exact = [(column, value) for column, value in matches if value.casefold() == needle]
            column, value = (exact or matches)[0]
            hits.append(SearchHit(identity, "Exact" if exact else "Partial", column, value, True))
        project_keys = {item.identity.key for item in hits}
        for hit in self._search_local_index(query, tax_id or str(self.project.config.get("organism_tax_id") or "")):
            if hit.identity.key not in project_keys and (not entity_type or hit.identity.entity_type == entity_type):
                hits.append(hit)
        return sorted(hits, key=lambda hit: (hit.match_type != "Exact", hit.identity.display_name.casefold(), hit.identity.key))

    def _search_local_index(self, query: str, tax_id: str) -> list[SearchHit]:
        """Search the existing mapping cache without network access or loading it in memory."""
        if not self.identification_index.is_file():
            return []
        pattern = "%" + query.strip().replace("%", "\\%").replace("_", "\\_") + "%"
        try:
            with sqlite3.connect(self.identification_index.resolve().as_uri() + "?mode=ro", uri=True) as connection:
                rows = connection.execute(
                    "SELECT source, query_id, query_type, tax_id FROM annotation_cache "
                    "WHERE source IN ('uniprot','ncbi') AND (?='' OR tax_id=?) "
                    "AND query_id LIKE ? ESCAPE '\\' ORDER BY query_id LIMIT 100",
                    (tax_id, tax_id, pattern)).fetchall()
        except (sqlite3.Error, OSError):
            return []
        result = []
        for source_name, value, query_type, row_tax in rows:
            column = {"uniprot": "uniprot_accession", "gene_symbol": "gene_symbol",
                      "ncbi_gene": "ncbi_gene_id", "entrez": "ncbi_gene_id",
                      "ensembl_gene": "ensembl_gene_id", "ensembl_protein": "ensembl_protein_id",
                      "refseq": "refseq_protein_id"}.get(str(query_type).lower(), "original_id")
            entity_type_value = "protein" if column in {"uniprot_accession", "refseq_protein_id", "ensembl_protein_id"} else "gene" if column != "original_id" else "unresolved"
            identity = BiologicalIdentity("|".join((str(row_tax), entity_type_value, str(value).casefold(), "external")),
                entity_type_value, "Identity available in local cache; biological resolution may be incomplete",
                str(row_tax), "", "", "External entity", {column: (str(value),)},
                f"Local {source_name} identification cache")
            result.append(SearchHit(identity, "Exact" if str(value).casefold() == query.casefold() else "Partial",
                                    column, str(value), False))
        return result

    def runs(self) -> dict[str, list[str]]:
        return {"presence": list_presence_runs(self.project),
                "differential": list_differential_runs(self.project),
                "comparison": list_comparison_runs(self.project)}

    def historical_results(self, identity: BiologicalIdentity) -> tuple[str, pd.DataFrame]:
        from .cross_module_integration import CrossModuleIndex, default_registry
        path=self.project.root/"analyses/integration/cross_module_index.sqlite"
        index=CrossModuleIndex(path,default_registry())
        if not path.is_file() or not index.healthy():
            return "Historical integration index is unavailable; no analysis was recalculated.",pd.DataFrame()
        queries=[]
        for key in ("uniprot_accession","ncbi_gene_id","ensembl_gene_id","ensembl_protein_id","refseq_protein_id","gene_symbol","original_id","feature_id"):
            queries.extend(identity.identifiers.get(key,()))
        if identity.source_row:queries.append(identity.source_row)
        records={}
        for query in queries:
            for row in index.search(query):records[(row["module"],row["run_id"],row["id"])]=row
        if not records:return "No matching historical result was found.",pd.DataFrame()
        frame=pd.DataFrame(records.values())
        frame["participation_context"]=frame.get("record_type","")
        frame["historical_result_notice"]="Set-level p-values and FDR are not entity-level statistics."
        return "Historical results are loaded from frozen run indexes.",frame

    @staticmethod
    def _matching_rows(frame: pd.DataFrame, identity: BiologicalIdentity) -> pd.DataFrame:
        if frame.empty:
            return frame.copy()
        masks = []
        if "source_row" in frame.columns and identity.source_row:
            return frame.loc[frame["source_row"].astype(str) == identity.source_row].copy()
        for column, values in identity.identifiers.items():
            if column in frame.columns and values:
                folded = {item.casefold() for item in values}
                masks.append(frame[column].astype(str).str.casefold().isin(folded))
        if not masks:
            return frame.iloc[0:0].copy()
        mask = masks[0]
        for item in masks[1:]:
            mask = mask | item
        return frame.loc[mask].copy()

    def original_values(self, identity: BiologicalIdentity) -> pd.DataFrame:
        relative = self.project.config.get("input", {}).get("processed_file")
        if not relative:
            return pd.DataFrame()
        path = self.project.root / relative
        if not path.is_file():
            return pd.DataFrame()
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        rows = self._matching_rows(frame.assign(source_row=range(1, len(frame) + 1)), identity)
        if rows.empty:
            return rows
        records = []
        primary = next((name for name, item in self.project.config.get("columns", {}).items()
                        if item.get("primary_identifier")), "")
        for spec in quantitative_columns(self.project):
            column = spec["column"]
            if column not in rows:
                continue
            configured = self.project.config.get("columns", {}).get(column, {})
            for _, row in rows.iterrows():
                records.append({"experiment": self.project.config.get("experiment", {}).get("name", self.project.name),
                    "dataset": identity.dataset, "condition": spec["condition"],
                    "biological_replicate": spec["replicate"] if configured.get("replicate_type", "biological") == "biological" else "",
                    "technical_replicate": spec["replicate"] if configured.get("replicate_type") == "technical" else "",
                    "original_identifier": row.get(primary, next(iter(identity.identifiers.get("original_id", ("",))), "")),
                    "source_row": identity.source_row, "value": row[column],
                    "quantification_method": spec["quantification_type"],
                    "scale": configured.get("value_scale", "unknown"), "value_origin": "Original imported value",
                    "imputed": False})
        return pd.DataFrame(records)

    def presence(self, identity: BiologicalIdentity, run_id: str | None) -> dict[str, Any]:
        if not run_id:
            return {"state": "Analysis not selected", "tables": {}}
        root = self.project.root / "analyses/presence_absence/runs" / run_id
        if not root.is_dir():
            return {"state": "Selected analysis is unavailable", "tables": {}}
        tables = {}
        for name in ("presence_matrix", "condition_detection", "classification", "condition_summary"):
            candidates = (root / "tables" / f"{name}.csv", root / f"{name}.csv")
            path = next((item for item in candidates if item.is_file()), None)
            if path:
                tables[name] = self._matching_rows(pd.read_csv(path, dtype=str, keep_default_na=False), identity)
        matched = any(not frame.empty for frame in tables.values())
        state = "Identifier absent from the selected run"
        detection = tables.get("condition_detection", pd.DataFrame())
        if not detection.empty and "n_detected" in detection:
            counts = pd.to_numeric(detection["n_detected"], errors="coerce").fillna(0)
            reproducible = detection.get("reproducible", pd.Series(dtype=str)).astype(str).str.casefold().isin({"true", "1"})
            state = ("Entity detected according to the selected run" if reproducible.any()
                     else "Insufficient detection according to the selected run" if counts.gt(0).any()
                     else "Entity not detected according to the selected run criteria")
        elif matched:
            state = "Entity classified in the selected run; see the preserved result fields"
        return {"state": state, "tables": tables, "run_id": run_id}

    def differential(self, identity: BiologicalIdentity, run_id: str | None) -> dict[str, Any]:
        if not run_id:
            return {"state": "Analysis not selected", "table": pd.DataFrame()}
        loaded = load_differential_run(self.project, run_id)
        rows = self._matching_rows(loaded["tables"].get("all_results", pd.DataFrame()), identity)
        state = "Entity not tested statistically in the selected run"
        if not rows.empty:
            tested = rows.get("tested")
            significant = next((rows[column] for column in ("combined_significant", "significant", "is_significant")
                                if column in rows), None)
            if tested is not None and not tested.astype(str).str.casefold().isin({"true", "1"}).any():
                state = "Entity not tested statistically in the selected run"
            elif significant is not None and not significant.astype(str).str.casefold().isin({"true", "1"}).any():
                state = "No statistically significant difference in the selected run; this is not biological equivalence"
            else:
                state = "Differential result available; see preserved significance and classification fields"
        return {"state": state, "table": rows, "run_id": run_id, "metadata": loaded["metadata"]}

    def comparison(self, identity: BiologicalIdentity, run_id: str | None) -> dict[str, Any]:
        if not run_id:
            return {"state": "Analysis not selected", "tables": {}}
        loaded = load_comparison_run(self.project, run_id)
        tables = {name: self._matching_rows(frame, identity) for name, frame in loaded["tables"].items()}
        state = "Comparison result available" if any(not item.empty for item in tables.values()) else "Entity absent from the selected comparison"
        return {"state": state, "tables": tables, "run_id": run_id,
                "config": loaded["config"], "manifest": loaded["manifest"]}

    def export(self, identity: BiologicalIdentity, destination: Path, *, presence_run: str | None = None,
               differential_run: str | None = None, comparison_run: str | None = None) -> Path:
        destination = Path(destination)
        destination.mkdir(parents=True, exist_ok=True)
        tables: dict[str, pd.DataFrame] = {"original_values": self.original_values(identity)}
        presence = self.presence(identity, presence_run)
        tables.update({f"presence_{name}": frame for name, frame in presence.get("tables", {}).items()})
        differential = self.differential(identity, differential_run)
        tables["differential"] = differential.get("table", pd.DataFrame())
        comparison = self.comparison(identity, comparison_run)
        tables.update({f"comparison_{name}": frame for name, frame in comparison.get("tables", {}).items()})
        files = []
        for name, frame in tables.items():
            if not frame.empty:
                path = destination / f"{name}.csv"
                frame.to_csv(path, index=False)
                files.append(path.name)
        provenance = {"identity": identity.to_dict(), "project": self.project.name,
            "selected_runs": {"presence": presence_run, "differential": differential_run, "comparison": comparison_run},
            "states": {"presence": presence["state"], "differential": differential["state"], "comparison": comparison["state"]},
            "files": files, "note": "Frozen results were exported without recalculation."}
        (destination / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
        return destination


def identity_from_record(project: Project, module_id: str, run_id: str,
                         record: dict[str, Any], metadata: dict[str, Any] | None = None) -> BiologicalIdentity:
    """Build a conservative identity from one persisted result row without guessing mappings."""
    metadata = metadata or {}
    aliases = {
        "uniprot_accession": ("uniprot_accession", "canonical_uniprot", "UniProt"),
        "gene_symbol": ("gene_symbol", "Gene_symbol"), "ncbi_gene_id": ("ncbi_gene_id", "NCBI_Gene_ID"),
        "ensembl_gene_id": ("ensembl_gene_id",), "ensembl_protein_id": ("ensembl_protein_id",),
        "refseq_protein_id": ("refseq_protein_id", "refseq_id"),
        "original_id": ("original_id", "original_identifier", "input_id"),
        "feature_id": ("feature_id", "Feature ID"),
    }
    identifiers = {}
    for canonical, names in aliases.items():
        values = tuple(dict.fromkeys(item for name in names for item in _values(record.get(name))))
        if values: identifiers[canonical] = values
    group_value=str(record.get("protein_group","")).strip().casefold()
    group = group_value not in {"", "false", "0", "no", "none", "nan"} or len(identifiers.get("uniprot_accession", ())) > 1
    ambiguous = str(record.get("mapping_status", "")).casefold() == "ambiguous"
    proteins = identifiers.get("uniprot_accession", ())
    if ambiguous: entity_type = "ambiguous"
    elif group: entity_type = "protein_group"
    elif proteins: entity_type = "isoform" if "-" in proteins[0] else "protein"
    elif identifiers.get("ncbi_gene_id") or identifiers.get("ensembl_gene_id") or identifiers.get("gene_symbol"): entity_type = "gene"
    else: entity_type = "experimental_feature"
    tax_id = str(record.get("tax_id") or record.get("taxonomy_id") or metadata.get("tax_id") or
                 project.config.get("organism_tax_id") or "")
    organism = str(record.get("organism") or metadata.get("organism") or project.config.get("organism_name") or "")
    source_row = str(record.get("source_row") or "")
    canonical = next(iter(proteins or identifiers.get("ncbi_gene_id", ()) or identifiers.get("ensembl_gene_id", ())
                          or identifiers.get("original_id", ()) or identifiers.get("feature_id", ()) or (source_row or "unresolved",)))
    comparison_config=metadata.get("comparison_config",{}) if isinstance(metadata.get("comparison_config",{}),dict) else {}
    configured_projects=[str(comparison_config.get(side,{}).get("source_project") or "") for side in ("a","b")]
    present_projects=[value for side,value in zip(("A","B"),configured_projects)
                      if value and str(record.get(side+"_present","true")).casefold() not in {"false","0","no"}]
    source_projects=present_projects or [str(value) for value in metadata.get("source_projects",[]) if value]
    origin_project = str(metadata.get("source_project") or (" | ".join(source_projects) if source_projects else project.root))
    context = {"project": origin_project, "project_name": project.name,
        "experiment": metadata.get("experiment_name") or project.config.get("experiment", {}).get("name"),
        "dataset": metadata.get("dataset_name") or project.config.get("input", {}).get("dataset_name"),
        "source_module": module_id, "source_run_id": run_id,
        "source_result_type": record.get("record_type") or record.get("membership_role") or "result row",
        "contrast": metadata.get("contrast") or record.get("contrast") or "",
        "condition_A": metadata.get("condition_A") or record.get("condition_A") or "",
        "condition_B": metadata.get("condition_B") or record.get("condition_B") or "",
        "statistical_method": metadata.get("statistical_method") or record.get("statistical_method") or "",
        "snapshot": metadata.get("snapshot_id") or metadata.get("database_snapshot_id") or "",
        "source_projects": source_projects,
        "source_record": {str(key):str(value) for key,value in record.items()},
        "parameters": metadata}
    key = "|".join((origin_project.casefold(), tax_id, entity_type, canonical.casefold(),
                    source_row if entity_type in {"protein_group", "ambiguous", "experimental_feature"} else ""))
    return BiologicalIdentity(key, entity_type, "Ambiguous identity; explicit review required" if ambiguous else "Persisted result identity",
        tax_id, organism, source_row, str(context["dataset"] or project.name), identifiers,
        f"{module_id} run {run_id}", "", context)


def load_navigation_state(project: Project) -> dict[str, Any]:
    value = project.config.get("protein_explorer", {})
    return value if isinstance(value, dict) else {}


def save_navigation_state(project: Project, open_tabs: Iterable[BiologicalIdentity], selected_key: str,
                          history: Iterable[BiologicalIdentity], history_index: int) -> None:
    project.config["protein_explorer"] = {"open_tabs": [item.to_dict() for item in open_tabs],
        "selected_key": selected_key, "history": [item.to_dict() for item in history],
        "history_index": history_index}
    project.save()
