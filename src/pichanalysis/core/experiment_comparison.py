"""Offline comparison of frozen, independent experimental datasets.

Presence sets are descriptive. Differential labels use only previously
persisted classifications and never recalculate statistics.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import uuid
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .column_mapping import suggest_columns
from .entity_identity import tokens
from .identifier_detection import IdentifierType
from .importer import read_table


class ComparisonError(ValueError):
    pass


TYPE_ALIASES = {"entrez": "ncbi_gene", "refseq_protein": "refseq"}
IDENTITY_COLUMNS = {"uniprot": "uniprot_accession", "gene_symbol": "gene_symbol",
    "ncbi_gene": "ncbi_gene_id", "ensembl_gene": "ensembl_gene_id",
    "ensembl_protein": "ensembl_protein_id", "refseq": "refseq_id"}
SUPPORTED_TYPES = {item.value for item in IdentifierType} - {"unknown"} | {"original"}
MASTER_COLUMNS = ("comparison_entity", "comparison_entity_type", "A_present", "B_present",
    "A_original_identifier", "B_original_identifier", "A_source_rows", "B_source_rows",
    "A_mapping_status", "B_mapping_status", "match_basis", "mapping_provenance")
DIFF_COLUMNS = ("comparison_entity", "A_direction", "A_effect", "A_log2FC", "A_P.Value",
    "A_adj.P.Val", "A_combined_significant", "B_direction", "B_effect", "B_log2FC",
    "B_P.Value", "B_adj.P.Val", "B_combined_significant", "direction_pattern",
    "significance_pattern", "comparison_class", "A_state", "B_state",
    "A_tested", "B_tested", "A_statistical_method", "B_statistical_method",
    "A_significance_metric", "B_significance_metric", "A_n_A_model", "A_n_B_model",
    "B_n_A_model", "B_n_B_model", "A_result_class", "B_result_class",
    "A_significance_threshold", "B_significance_threshold",
    "A_minimum_absolute_effect", "B_minimum_absolute_effect",
    "B_oriented_effect", "B_orientation")
DIFFERENTIAL_STATES = ("Significantly increased", "Not significant", "Significantly decreased")
DIFFERENTIAL_SET_KEYS = {f"differential_{a}_{b}": (a, b)
    for a in ("increased", "not_significant", "decreased")
    for b in ("increased", "not_significant", "decreased")}
QUALITATIVE_SET_KEYS = {f"detection_{a}_{b}": (a, b)
    for a in ("both", "first", "second") for b in ("both", "first", "second")}
QUALITATIVE_STATES = {"both": "Detected in both conditions",
    "first": "Exclusive to first condition", "second": "Exclusive to second condition"}


@dataclass(frozen=True)
class TableSpec:
    path: str
    identifier_column: str
    identifier_type: str
    sheet: str | None = None
    alias: str = ""
    source_kind: str = "external"
    source_project: str | None = None


@dataclass(frozen=True)
class ComparisonSpec:
    a: TableSpec
    b: TableSpec
    comparison_type: str
    mapping_path: str | None = None
    differential_a: str | None = None
    differential_b: str | None = None
    comparable_contrasts: bool = False
    differential_match_a: bool = False
    differential_match_b: bool = False
    contrast_orientation_b: str = "same"
    presence_a: str | None = None
    presence_b: str | None = None
    condition_a_first: str = ""
    condition_a_second: str = ""
    condition_b_first: str = ""
    condition_b_second: str = ""
    condition_correspondence_confirmed: bool = False
    contrast_orientation_confirmed: bool = False


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_project(current, path: str | None):
    if not path or Path(path).resolve() == Path(current.root).resolve():
        return current
    from .project import open_project
    try:
        return open_project(Path(path))
    except Exception as error:
        raise ComparisonError(f"Source project is unavailable or invalid: {error}") from error


def project_identity(project) -> dict:
    root = Path(project.root).resolve()
    config = getattr(project, "config", {})
    config_path = root / "project.json"
    return {"source_root": str(root), "project_name": config.get("project_name"),
        "project_sha256": sha256(config_path) if config_path.is_file() else None,
        "experiment": config.get("experiment", {}), "dataset_id": config.get("input", {}).get("dataset_id"),
        "dataset": config.get("input", {}).get("processed_file"),
        "organism_name": config.get("organism_name"), "organism_tax_id": config.get("organism_tax_id")}


def suggestions(frame: pd.DataFrame) -> dict:
    """Suggestions only: callers must request explicit user confirmation."""
    return suggest_columns(frame)


def canonical_type(value: str) -> str:
    return TYPE_ALIASES.get(value, value)


def _normal(value: str, kind: str) -> str:
    value = str(value).strip()
    return value.upper() if kind != "original" else value


def _blank(value: object) -> bool:
    return pd.isna(value) or str(value).strip().casefold() in {"", "na", "nan", "none", "null"}


def _read_source(path: Path, sheet: str | None):
    try:
        return read_table(path, sheet)
    except Exception as error:
        # The shared importer deliberately rejects delimiter-free CSV. A valid
        # one-column experimental table is still sufficient for presence sets.
        if path.suffix.lower() not in {".csv", ".tsv"} or "delimiter" not in str(error).lower():
            raise
        frame = pd.read_csv(path, sep="\t" if path.suffix.lower() == ".tsv" else ",",
            encoding="utf-8-sig")
        if len(frame.columns) != 1 or frame.empty or frame.columns[0].startswith("Unnamed:"):
            raise
        return frame, None

def _mapping_index(frame: pd.DataFrame, source_type: str, target_type: str) -> dict[str, set[str]]:
    source, target = IDENTITY_COLUMNS.get(source_type), IDENTITY_COLUMNS.get(target_type)
    if not source or not target or source not in frame or target not in frame:
        return {}
    index: dict[str, set[str]] = {}
    for _, row in frame.iterrows():
        for left in tokens(row[source]):
            for right in tokens(row[target]):
                index.setdefault(_normal(left, source_type), set()).add(_normal(right, target_type))
    return index


def _resolve(frame: pd.DataFrame, spec: TableSpec, target_type: str,
             mapping: pd.DataFrame | None, provenance: str):
    if spec.identifier_column not in frame:
        raise ComparisonError(f"Identifier column not found: {spec.identifier_column}")
    source_type = canonical_type(spec.identifier_type)
    lookup = _mapping_index(mapping, source_type, target_type) if mapping is not None else {}
    entities: dict[str, dict] = {}
    ambiguous, unmapped = [], []
    for row_number, (_, record) in enumerate(frame.iterrows(), 1):
        raw = record[spec.identifier_column]
        if spec.source_kind.startswith("presence:") and "source_row" in frame:
            try:
                row_number = int(record["source_row"])
            except (TypeError, ValueError) as error:
                raise ComparisonError("Frozen Presence source rows are invalid.") from error
        if _blank(raw):
            unmapped.append({"source_row": row_number, "original_identifier": "", "status": "Unmapped"})
            continue
        original = str(raw).strip()
        # A protein group remains one experimental row. Members contribute only
        # to qualitative set membership; intensities are never duplicated.
        members = tokens(original) if source_type == "uniprot" and target_type != "original" else (original,)
        for member in members:
            if source_type == target_type or target_type == "original":
                targets, status = {_normal(member, source_type)}, "Exact"
            elif mapping is None:
                unmapped.append({"source_row": row_number, "original_identifier": original,
                    "status": "Mapping required"})
                continue
            else:
                targets, status = lookup.get(_normal(member, source_type), set()), "Mapped"
            if len(targets) > 1:
                ambiguous.append({"source_row": row_number, "original_identifier": original,
                    "source_member": member, "candidate_targets": ";".join(sorted(targets)),
                    "status": "Ambiguous", "mapping_provenance": provenance})
                continue
            if not targets:
                unmapped.append({"source_row": row_number, "original_identifier": original,
                    "status": "Unmapped", "mapping_provenance": provenance})
                continue
            entity = next(iter(targets))
            item = entities.setdefault(entity, {"rows": set(), "original": set(), "status": set(),
                "basis": set(), "provenance": set()})
            item["rows"].add(row_number)
            item["original"].add(original)
            item["status"].add(status)
            item["basis"].add("group membership" if len(members) > 1 else
                "exact identifier" if status == "Exact" else "persisted mapping")
            if status == "Mapped":
                item["provenance"].add(provenance)
    original_ids = [str(value).strip() for value in frame[spec.identifier_column] if not _blank(value)]
    duplicate_rows = len(original_ids) - len(set(original_ids))
    return entities, ambiguous, unmapped, duplicate_rows


def _joined(item: dict | None, field: str) -> str:
    return ";".join(map(str, sorted(item[field], key=str))) if item else ""


def _master(a: dict, b: dict, kind: str) -> pd.DataFrame:
    rows = []
    for entity in sorted(a.keys() | b.keys()):
        left, right = a.get(entity), b.get(entity)
        rows.append({"comparison_entity": entity, "comparison_entity_type": kind,
            "A_present": bool(left), "B_present": bool(right),
            "A_original_identifier": _joined(left, "original"),
            "B_original_identifier": _joined(right, "original"),
            "A_source_rows": _joined(left, "rows"), "B_source_rows": _joined(right, "rows"),
            "A_mapping_status": _joined(left, "status") if left else "Not present",
            "B_mapping_status": _joined(right, "status") if right else "Not present",
            "match_basis": ";".join(filter(None, (_joined(left, "basis"), _joined(right, "basis")))),
            "mapping_provenance": ";".join(filter(None, (_joined(left, "provenance"),
                _joined(right, "provenance"))))})
    return pd.DataFrame(rows, columns=MASTER_COLUMNS)


def _differential_index(frame: pd.DataFrame, entities: set[str], kind: str):
    eligible = ("original_identifier", "original_id", "feature_id") if kind == "original" else (
        IDENTITY_COLUMNS.get(kind, ""),)
    columns = [name for name in eligible if name in frame]
    index, collisions = {}, set()
    for _, row in frame.iterrows():
        matches = set()
        for name in columns:
            parts = tokens(row[name])
            selected = {part.upper() for part in parts if part.upper() in entities}
            if len(parts) > 1:
                collisions.update(selected)
                continue
            matches.update(selected)
        for entity in matches:
            if entity in index:
                collisions.add(entity)
            else:
                index[entity] = row.to_dict()
    for entity in collisions:
        index.pop(entity, None)
    return index, collisions


def compare_presence(detection_a: pd.DataFrame, detection_b: pd.DataFrame,
                     entities_a: dict, entities_b: dict, conditions: tuple[str, str, str, str]
                     ) -> pd.DataFrame:
    """Compare frozen reproducibility decisions without recalculating detection."""
    a_first, a_second, b_first, b_second = conditions
    def index(frame: pd.DataFrame, first: str, second: str) -> dict:
        if not {"source_row", "condition", "n_detected", "n_total_replicates", "reproducible"} <= set(frame):
            raise ComparisonError("The Presence run lacks the frozen condition detection fields.")
        if not {first, second} <= set(frame.condition.astype(str)) or first == second:
            raise ComparisonError("Select two distinct conditions from each Presence run.")
        return {(str(row.source_row), str(row.condition)): row for row in frame.itertuples(index=False)}
    left, right = index(detection_a, a_first, a_second), index(detection_b, b_first, b_second)
    def state(entity: str, entities: dict, lookup: dict, first: str, second: str):
        item = entities.get(entity)
        if item is None:
            return "Identifier absent from table", None, None
        rows = item["rows"]
        if len(rows) != 1 or "group membership" in item["basis"]:
            return "Ambiguous identity", None, None
        row = str(next(iter(rows)))
        first_row, second_row = lookup.get((row, first)), lookup.get((row, second))
        if first_row is None or second_row is None:
            return "Not comparable", None, None
        def detected(value):
            return str(value).casefold() in {"true", "1", "yes"}
        a, b = detected(first_row.reproducible), detected(second_row.reproducible)
        counts = (int(first_row.n_detected), int(second_row.n_detected))
        if a and b:
            result = "Detected in both conditions"
        elif a and counts[1] == 0:
            result = "Exclusive to first condition"
        elif b and counts[0] == 0:
            result = "Exclusive to second condition"
        elif counts == (0, 0):
            result = "Not detected"
        else:
            result = "Insufficient detection"
        return result, first_row, second_row
    rows = []
    for entity in sorted(entities_a.keys() | entities_b.keys()):
        a_state, a1, a2 = state(entity, entities_a, left, a_first, a_second)
        b_state, b1, b2 = state(entity, entities_b, right, b_first, b_second)
        transition = f"{a_state} / {b_state}"
        if a_state == b_state and a_state.startswith("Exclusive"):
            transition = "Exclusive maintained"
        elif {a_state, b_state} == {"Exclusive to first condition", "Exclusive to second condition"}:
            transition = "Exclusive inverted"
        result = {"comparison_entity": entity, "A_detection_state": a_state,
            "B_detection_state": b_state, "transition": transition}
        for prefix, items in (("A", (a1, a2)), ("B", (b1, b2))):
            for position, item in enumerate(items, 1):
                result[f"{prefix}_condition_{position}_detected"] = item.n_detected if item else pd.NA
                result[f"{prefix}_condition_{position}_total"] = item.n_total_replicates if item else pd.NA
                result[f"{prefix}_condition_{position}_fraction"] = item.detection_fraction if item else pd.NA
        rows.append(result)
    return pd.DataFrame(rows)


def _sig(row: dict | None) -> bool | None:
    if row is None:
        return None
    value = str(row.get("combined_significant", "")).casefold()
    return True if value in {"true", "1", "yes"} else False if value in {"false", "0", "no"} else None


def _direction(row: dict | None) -> str:
    if row is None:
        return "Not tested"
    raw = str(row.get("effect_direction", "")).casefold()
    return "Up" if raw in {"up", "positive", "increase", "higher_in_condition_a"} else "Down" if raw in {
        "down", "negative", "decrease", "higher_in_condition_b"} else "Unknown"


def _tested(row: dict | None) -> bool:
    return row is not None and str(row.get("tested", "true")).casefold() in {"true", "1", "yes"}


def _state(row: dict | None, reverse: bool = False) -> str:
    if not _tested(row):
        return "Not tested"
    significant = _sig(row)
    if significant is None:
        return "Not comparable"
    if not significant:
        return "Not significant"
    direction = _direction(row)
    if reverse:
        direction = {"Up": "Down", "Down": "Up"}.get(direction, direction)
    return {"Up": "Significantly increased", "Down": "Significantly decreased"}.get(
        direction, "Not comparable")


def compare_differential(frame_a: pd.DataFrame, frame_b: pd.DataFrame,
                         entities: set[str], comparable: bool, identity_type: str = "uniprot",
                         orientation_b: str = "same") -> tuple[pd.DataFrame, dict]:
    if orientation_b not in {"same", "reversed"}:
        raise ComparisonError("Confirm whether the second contrast has the same or reversed biological orientation.")
    a, ambiguous_a = _differential_index(frame_a, entities, identity_type)
    b, ambiguous_b = _differential_index(frame_b, entities, identity_type)
    rows = []
    for entity in sorted(entities):
        left, right = a.get(entity), b.get(entity)
        da, db, sa, sb = _direction(left), _direction(right), _sig(left), _sig(right)
        state_a, state_b = _state(left), _state(right, orientation_b == "reversed")
        if not comparable or entity in ambiguous_a | ambiguous_b:
            pattern, cls = "Not comparable / not tested", "Not comparable"
        elif state_a == "Not tested" or state_b == "Not tested":
            pattern, cls = "Not tested", "Not tested"
        elif state_a == "Not comparable" or state_b == "Not comparable":
            pattern, cls = "Not comparable", "Not comparable"
        else:
            pattern = f"{state_a} / {state_b}"
            if state_a == state_b == "Significantly increased":
                cls = "Significant up in both"
            elif state_a == state_b == "Significantly decreased":
                cls = "Significant down in both"
            elif state_a == state_b == "Not significant":
                cls = "Not significant in either"
            elif state_a != "Not significant" and state_b != "Not significant":
                cls = "Significant opposite direction"
            elif state_a != "Not significant":
                cls = "Significant only in A"
            else:
                cls = "Significant only in B"
        result = {"comparison_entity": entity, "A_direction": da, "B_direction": db,
            "direction_pattern": pattern, "significance_pattern":
            f"{sa if sa is not None else 'NA'} / {sb if sb is not None else 'NA'}",
            "comparison_class": cls, "A_state": state_a, "B_state": state_b,
            "A_tested": _tested(left), "B_tested": _tested(right),
            "B_orientation": orientation_b}
        for prefix, row in (("A", left), ("B", right)):
            for output, names in (("effect", ("effect",)), ("log2FC", ("log2FC",)),
                    ("P.Value", ("P.Value", "p_value")), ("adj.P.Val", ("adj.P.Val", "fdr")),
                    ("combined_significant", ("combined_significant",)),
                    ("statistical_method", ("statistical_method",)),
                    ("significance_metric", ("significance_metric",)),
                    ("n_A_model", ("n_A_model",)), ("n_B_model", ("n_B_model",)),
                    ("result_class", ("result_class",))):
                result[f"{prefix}_{output}"] = next((row[name] for name in names if row is not None
                    and name in row and str(row[name]).strip()), pd.NA)
        original_b = pd.to_numeric(result["B_effect"], errors="coerce")
        result["B_oriented_effect"] = (-original_b if orientation_b == "reversed" else original_b)
        rows.append(result)
    return pd.DataFrame(rows, columns=DIFF_COLUMNS), {"ambiguous_A": sorted(ambiguous_a),
        "ambiguous_B": sorted(ambiguous_b)}


def _workbook(tables: dict[str, pd.DataFrame], summary: dict, path: Path) -> None:
    labels = {"master_comparison": "Master", "a_only": "A only", "b_only": "B only",
        "shared": "Shared", "ambiguous": "Ambiguous", "unmapped_a": "Unmapped A",
        "unmapped_b": "Unmapped B", "differential_comparison": "Differential",
        "significant_up_both": "Up both", "significant_down_both": "Down both",
        "opposite_direction": "Opposite", "significant_only_a": "Only A changed",
        "significant_only_b": "Only B changed",
        "qualitative_a": "Qualitative A", "qualitative_b": "Qualitative B",
        "differential_not_tested": "Not tested", "differential_not_comparable": "Not comparable",
        "differential_ambiguous": "Ambiguous differential"}
    labels.update({"qualitative_comparison": "Detection transitions",
        "exclusive_maintained": "Exclusive maintained", "exclusive_inverted": "Exclusive inverted",
        "membership_counts": "Membership counts", "differential_counts": "Differential counts",
        "behavior_matrix": "Behavior matrix", "detection_transition_counts": "Detection counts"})
    labels.update({name: f"Pattern {index:02d}" for index, name in
        enumerate(DIFFERENTIAL_SET_KEYS, 1)})
    labels.update({name: f"Detection {index:02d}" for index, name in
        enumerate(QUALITATIVE_SET_KEYS, 1)})
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        pd.DataFrame(summary.items(), columns=["metric", "value"]).to_excel(writer,
            sheet_name="Summary", index=False)
        for name, frame in tables.items():
            frame.to_excel(writer, sheet_name=labels[name], index=False)


def _bar_graph(title: str, values: dict[str, int], path: Path) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    image = QImage(900, max(360, 105 + len(values) * 60), QImage.Format_RGB32)
    image.fill(Qt.white)
    painter = QPainter(image)
    painter.setFont(QFont("Arial", 15))
    painter.drawText(25, 35, title)
    maximum = max(values.values(), default=1) or 1
    for position, (label, count) in enumerate(values.items()):
        y = 75 + position * 60
        painter.setBrush(QColor("#4682b4"))
        painter.drawRect(240, y, int(530 * count / maximum), 35)
        painter.drawText(20, y + 25, label)
        painter.drawText(795, y + 25, str(count))
    painter.end()
    image.save(str(path), "PNG")


def _overlap_graph(counts: dict[str, int], path: Path) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor, QImage, QPainter
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    image = QImage(900, 520, QImage.Format_RGB32); image.fill(Qt.white)
    painter = QPainter(image)
    painter.setPen(QColor("#17324d"))
    painter.drawText(40, 45, "Dataset membership overlap (comparison identity)")
    for x, color in ((220, QColor(51, 130, 206, 110)), (390, QColor(230, 102, 76, 110))):
        painter.setBrush(color); painter.drawEllipse(x, 110, 300, 300)
    for x, label in ((150, f"A only: {counts['A only']}"),
                     (410, f"Shared: {counts['Shared']}"),
                     (700, f"B only: {counts['B only']}")):
        painter.drawText(x, 455, label)
    painter.end(); image.save(str(path), "PNG")


def _matrix_graph(frame: pd.DataFrame, path: Path) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor, QImage, QPainter
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    image = QImage(930, 570, QImage.Format_RGB32); image.fill(Qt.white)
    painter = QPainter(image)
    painter.drawText(45, 40, "Differential behavior matrix (descriptive classes)")
    names = DIFFERENTIAL_STATES
    for index, state in enumerate(names):
        painter.drawText(300 + index * 185, 90, state.replace("Significantly ", "Sig. "))
        painter.drawText(30, 155 + index * 130, state)
    maximum = max((int(((frame.A_state == a) & (frame.B_state == b)).sum())
        for a in names for b in names), default=1) or 1
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            count = int(((frame.A_state == a) & (frame.B_state == b)).sum())
            shade = int(235 - 170 * count / maximum)
            painter.fillRect(295 + j * 185, 110 + i * 130, 160, 100, QColor(shade, shade, 245))
            painter.drawText(370 + j * 185, 165 + i * 130, str(count))
    painter.end(); image.save(str(path), "PNG")


def _effect_graph(frame: pd.DataFrame, path: Path, reverse_b: bool) -> pd.DataFrame:
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QColor, QImage, QPainter
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    data = frame.copy()
    data["A_effect"] = pd.to_numeric(data.A_effect, errors="coerce")
    data["B_effect"] = pd.to_numeric(data.B_effect, errors="coerce")
    data = data[data.A_tested & data.B_tested & data.A_effect.notna() & data.B_effect.notna()].copy()
    if reverse_b:
        data["B_effect"] = -data.B_effect
    image = QImage(820, 680, QImage.Format_RGB32); image.fill(Qt.white)
    painter = QPainter(image)
    painter.drawText(40, 35, "Effect comparison (independent experiments; no joint statistical test)")
    painter.drawLine(100, 590, 760, 590); painter.drawLine(100, 590, 100, 80)
    if not data.empty:
        limit = max(float(data[["A_effect", "B_effect"]].abs().max().max()), 1e-12)
        painter.setBrush(QColor("#2563eb")); painter.setPen(QColor("#2563eb"))
        for row in data.itertuples(index=False):
            x = int(430 + 300 * row.A_effect / limit)
            y = int(335 - 230 * row.B_effect / limit)
            painter.drawEllipse(x - 3, y - 3, 6, 6)
    painter.end(); image.save(str(path), "PNG")
    return data[["comparison_entity", "A_effect", "B_effect"]]


def compare(project, spec: ComparisonSpec, *, run_id: str | None = None) -> Path:
    projects = (source_project(project, spec.a.source_project),
                source_project(project, spec.b.source_project))
    for item, source in zip((spec.a, spec.b), projects):
        if item.source_kind != "external" and not Path(item.path).resolve().is_relative_to(
                Path(source.root).resolve()):
            raise ComparisonError("The selected source table is outside its declared PichAnalysis project.")
    identities = tuple(project_identity(source) if item.source_kind != "external" else
        {"source_root": None, "source_kind": "external table", "project_name": None,
         "experiment": {}, "dataset": str(item.path), "organism_tax_id": None}
        for item, source in zip((spec.a, spec.b), projects))
    for item, identity in zip((spec.a, spec.b), identities):
        identity["selected_table"] = str(Path(item.path).resolve())
        if item.source_kind == "project":
            identity["dataset"] = Path(item.path).name
    taxa = [str(item.get("organism_tax_id") or "").strip() for item in identities]
    if (all(item.source_kind != "external" for item in (spec.a, spec.b)) and
            Path(projects[0].root).resolve() != Path(projects[1].root).resolve() and not all(taxa)):
        raise ComparisonError("Confirm matching organism tax IDs in both source projects before cross-project identifier comparison.")
    if all(taxa) and taxa[0] != taxa[1]:
        raise ComparisonError("Source organisms differ. Textually matching identifiers do not establish biological identity.")
    kind = canonical_type(spec.comparison_type)
    if kind not in set(IDENTITY_COLUMNS) | {"original"}:
        raise ComparisonError("Select a supported comparison identity.")
    if spec.a.identifier_type not in SUPPORTED_TYPES or spec.b.identifier_type not in SUPPORTED_TYPES:
        raise ComparisonError("Confirm a supported identifier type for each dataset.")
    if kind == "original" and canonical_type(spec.a.identifier_type) != canonical_type(spec.b.identifier_type):
        raise ComparisonError("Original identifiers require the same type on both sides.")
    if bool(spec.differential_a) != bool(spec.differential_b):
        raise ComparisonError("Select two Differential runs or neither.")
    if bool(spec.presence_a) != bool(spec.presence_b):
        raise ComparisonError("Select two Presence/Absence runs or neither. Create missing results in the existing module.")
    if spec.comparable_contrasts and not (spec.differential_a and spec.differential_b):
        raise ComparisonError("Select two Differential runs before confirming comparable contrasts.")
    if spec.comparable_contrasts and not spec.contrast_orientation_confirmed:
        raise ComparisonError("Confirm the biological orientation of both Differential contrasts.")
    if spec.contrast_orientation_b not in {"same", "reversed"}:
        raise ComparisonError("Confirm the biological orientation of the second contrast.")
    if spec.differential_a and spec.differential_b:
        for side, differential_run_id, confirmed in ((spec.a, spec.differential_a, spec.differential_match_a),
                                        (spec.b, spec.differential_b, spec.differential_match_b)):
            if side.source_kind.startswith("differential:") and side.source_kind != f"differential:{differential_run_id}":
                raise ComparisonError("Selected Differential run does not match the frozen table source.")
            if side.source_kind.startswith("differential:"):
                source = projects[0] if side is spec.a else projects[1]
                expected = Path(source.root) / "analyses/Differential/Statistics/runs" / differential_run_id / "results/differential_results_all.csv"
                if Path(side.path).resolve() != expected.resolve():
                    raise ComparisonError("The selected table does not belong to the confirmed Differential run.")
            if not confirmed and side.source_kind != f"differential:{differential_run_id}":
                raise ComparisonError("Confirm that each Differential run corresponds to its dataset.")
    presence_sources = None
    if spec.presence_a and spec.presence_b:
        if not spec.condition_correspondence_confirmed:
            raise ComparisonError("Confirm the biological correspondence of the selected Presence conditions.")
        presence_sources = []
        for side, source, presence_run_id, first, second in ((spec.a, projects[0], spec.presence_a, spec.condition_a_first,
                spec.condition_a_second), (spec.b, projects[1], spec.presence_b, spec.condition_b_first,
                spec.condition_b_second)):
            root_path = Path(source.root) / "analyses/presence_absence/runs" / presence_run_id
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,100}", presence_run_id) or not root_path.is_dir():
                raise ComparisonError("Selected Presence run is unavailable. Produce it in Presence/Absence.")
            if side.source_kind != f"presence:{presence_run_id}":
                raise ComparisonError("Select the classification table from the matching frozen Presence run.")
            if Path(side.path).resolve() != (root_path / "tables/classification.csv").resolve():
                raise ComparisonError("The selected table does not belong to the confirmed Presence run.")
            metadata = json.loads((root_path / "metadata.json").read_text(encoding="utf-8"))
            if first == second or first not in metadata["conditions"] or second not in metadata["conditions"]:
                raise ComparisonError("Select two distinct conditions from each Presence run.")
            presence_sources.append((root_path, metadata))
    frame_a, sheet_a = _read_source(Path(spec.a.path), spec.a.sheet)
    frame_b, sheet_b = _read_source(Path(spec.b.path), spec.b.sheet)
    mapping = pd.read_csv(spec.mapping_path, dtype=str, keep_default_na=False) if spec.mapping_path else None
    provenance = str(spec.mapping_path or "")
    a, ambiguous_a, unmapped_a, duplicates_a = _resolve(frame_a, spec.a, kind, mapping, provenance)
    b, ambiguous_b, unmapped_b, duplicates_b = _resolve(frame_b, spec.b, kind, mapping, provenance)
    master = _master(a, b, kind)
    tables = {"master_comparison": master,
        "a_only": master.loc[master.A_present & ~master.B_present].copy(),
        "b_only": master.loc[~master.A_present & master.B_present].copy(),
        "shared": master.loc[master.A_present & master.B_present].copy(),
        "ambiguous": pd.DataFrame([{"side": side, **row} for side, records in
            (("A", ambiguous_a), ("B", ambiguous_b)) for row in records]),
        "unmapped_a": pd.DataFrame(unmapped_a), "unmapped_b": pd.DataFrame(unmapped_b)}
    presence_meta = None
    if presence_sources:
        detections = [pd.read_csv(root_path / "tables/condition_detection.csv", dtype=str,
            keep_default_na=False) for root_path, _ in presence_sources]
        qualitative = compare_presence(detections[0], detections[1], a, b,
            (spec.condition_a_first, spec.condition_a_second,
             spec.condition_b_first, spec.condition_b_second))
        tables["qualitative_comparison"] = qualitative
        for name, pattern in (("exclusive_maintained", "Exclusive maintained"),
                              ("exclusive_inverted", "Exclusive inverted")):
            tables[name] = qualitative[qualitative.transition == pattern].copy()
        for name, (first, second) in QUALITATIVE_SET_KEYS.items():
            tables[name] = qualitative[(qualitative.A_detection_state == QUALITATIVE_STATES[first]) &
                (qualitative.B_detection_state == QUALITATIVE_STATES[second])].copy()
        presence_meta = {"A": presence_sources[0][1], "B": presence_sources[1][1],
            "condition_correspondence": [spec.condition_a_first, spec.condition_b_first,
                spec.condition_a_second, spec.condition_b_second]}
        for identity, (_, metadata) in zip(identities, presence_sources):
            identity["presence_input_file"] = metadata.get("input_file")
            identity["presence_run_id"] = metadata.get("run_id")
    differential_meta = None
    differential_outputs = None
    if spec.differential_a and spec.differential_b:
        from .differential_analysis import load_run
        output_a, output_b = load_run(projects[0], spec.differential_a), load_run(projects[1], spec.differential_b)
        differential_taxa = [str(output["metadata"].get("organism_tax_id") or "").strip()
            for output in (output_a, output_b)]
        if all(differential_taxa) and differential_taxa[0] != differential_taxa[1]:
            raise ComparisonError("Differential source organisms differ; matching identifiers are insufficient.")
        differential_outputs = (output_a, output_b)
        for identity, output, selected_run in zip(identities, differential_outputs,
                                                  (spec.differential_a, spec.differential_b)):
            metadata = output["metadata"]
            identity["differential_run_id"] = selected_run
            identity["experiment"] = metadata.get("experiment") or identity.get("experiment", {})
            identity["dataset_id"] = metadata.get("dataset_id") or identity.get("dataset_id")
            identity["dataset"] = metadata.get("dataset_name") or identity.get("dataset")
            identity["organism_name"] = metadata.get("organism_name") or identity.get("organism_name")
            identity["organism_tax_id"] = metadata.get("organism_tax_id") or identity.get("organism_tax_id")
        diff, conflicts = compare_differential(output_a["tables"]["all_results"],
            output_b["tables"]["all_results"], set(master.comparison_entity),
            spec.comparable_contrasts, kind, spec.contrast_orientation_b)
        for prefix, output in (("A", output_a), ("B", output_b)):
            metadata = output["metadata"]
            diff[f"{prefix}_significance_threshold"] = metadata.get("fdr_threshold", pd.NA)
            diff[f"{prefix}_minimum_absolute_effect"] = metadata.get("minimum_absolute_effect", pd.NA)
            for column, key, default in (("statistical_method", "statistical_method", "limma"),
                                          ("significance_metric", "significance_metric", "fdr")):
                name = f"{prefix}_{column}"
                diff[name] = diff[name].fillna(metadata.get(key, default))
        tables["differential_comparison"] = diff
        tables["qualitative_a"] = output_a["tables"]["qualitative_candidates"].copy()
        tables["qualitative_b"] = output_b["tables"]["qualitative_candidates"].copy()
        differential_meta = {"A": output_a["metadata"], "B": output_b["metadata"],
            "statistical_method_A": output_a["metadata"].get("statistical_method", "limma"),
            "statistical_method_B": output_b["metadata"].get("statistical_method", "limma"),
            "significance_metric_A": output_a["metadata"].get("significance_metric", "fdr"),
            "significance_metric_B": output_b["metadata"].get("significance_metric", "fdr"),
            "contrast_orientation_B": spec.contrast_orientation_b,
            "method_comparison_warning": ("The selected runs use different statistical methods or significance criteria; their classes are descriptive and are not directly equivalent."
                if (output_a["metadata"].get("statistical_method", "limma"), output_a["metadata"].get("significance_metric", "fdr")) !=
                   (output_b["metadata"].get("statistical_method", "limma"), output_b["metadata"].get("significance_metric", "fdr")) else ""),
            "A_qualitative_rows": len(output_a["tables"]["qualitative_candidates"]),
            "B_qualitative_rows": len(output_b["tables"]["qualitative_candidates"]), **conflicts}
        compared_parameters = ("statistical_method", "significance_metric", "fdr_threshold",
            "minimum_absolute_effect", "prepared_scale", "quantification_type",
            "preparation_transformation", "preparation_normalization", "preparation_imputation")
        differential_meta["parameter_differences"] = [name for name in compared_parameters
            if output_a["metadata"].get(name) != output_b["metadata"].get(name)]
        if spec.comparable_contrasts:
            for name, (state_a, state_b) in DIFFERENTIAL_SET_KEYS.items():
                tables[name] = diff[(diff.A_state == f"Significantly {state_a}" if state_a != "not_significant"
                    else diff.A_state == "Not significant") &
                    (diff.B_state == f"Significantly {state_b}" if state_b != "not_significant"
                    else diff.B_state == "Not significant")].copy()
            tables["differential_not_tested"] = diff[diff.comparison_class == "Not tested"].copy()
            tables["differential_not_comparable"] = diff[diff.comparison_class == "Not comparable"].copy()
            for name, cls in (("significant_up_both", "Significant up in both"),
                    ("significant_down_both", "Significant down in both"),
                    ("opposite_direction", "Significant opposite direction"),
                    ("significant_only_a", "Significant only in A"),
                    ("significant_only_b", "Significant only in B")):
                tables[name] = diff[diff.comparison_class == cls].copy()
            if conflicts["ambiguous_A"] or conflicts["ambiguous_B"]:
                tables["differential_ambiguous"] = diff[diff.comparison_entity.isin(
                    conflicts["ambiguous_A"] + conflicts["ambiguous_B"])].copy()
    summary = {"Table A original rows": len(frame_a), "Table B original rows": len(frame_b),
        "A unique comparison entities": len(a), "B unique comparison entities": len(b),
        "A duplicate identifier rows": duplicates_a, "B duplicate identifier rows": duplicates_b,
        "A only": len(tables["a_only"]), "B only": len(tables["b_only"]),
        "Shared": len(tables["shared"]), "Ambiguous": len(tables["ambiguous"]),
        "Unmapped A": len(unmapped_a), "Unmapped B": len(unmapped_b)}
    for name in DIFFERENTIAL_SET_KEYS:
        if name in tables:
            summary[name] = len(tables[name])
    for name in ("differential_not_tested", "differential_not_comparable"):
        if name in tables:
            summary[name] = len(tables[name])
    if "qualitative_comparison" in tables:
        summary.update({name: len(tables[name]) for name in ("exclusive_maintained", "exclusive_inverted")})
        tables["detection_transition_counts"] = tables["qualitative_comparison"].transition.value_counts(
            dropna=False).rename_axis("transition").reset_index(name="count")
        master = master.merge(tables["qualitative_comparison"], on="comparison_entity", how="left",
            validate="one_to_one")
    if "differential_comparison" in tables:
        master = master.merge(tables["differential_comparison"], on="comparison_entity", how="left",
            validate="one_to_one")
    tables["master_comparison"] = master
    tables["membership_counts"] = pd.DataFrame([{"category": name, "count": len(tables[key])}
        for name, key in (("A only", "a_only"), ("Shared", "shared"), ("B only", "b_only"))])
    if "differential_comparison" in tables:
        tables["differential_counts"] = tables["differential_comparison"].comparison_class.value_counts(
            dropna=False).rename_axis("class").reset_index(name="count")
        tables["behavior_matrix"] = pd.DataFrame([{"A_state": state_a, "B_state": state_b,
            "count": len(tables[key])} for key, (state_a, state_b) in DIFFERENTIAL_SET_KEYS.items()])
    now = datetime.now(timezone.utc)
    identifier = run_id or f"{now.strftime('%Y%m%dT%H%M%SZ')}-{uuid.uuid4().hex[:8]}"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,100}", identifier):
        raise ComparisonError("Invalid comparison run ID.")
    root = Path(project.root) / "analyses/experiment_comparison/runs" / identifier
    if root.exists():
        raise ComparisonError("Comparison run ID already exists.")
    for folder in ("inputs/dataset_a", "inputs/dataset_b", "tables", "graphs"):
        (root / folder).mkdir(parents=True)
    try:
        for side, item in (("a", spec.a), ("b", spec.b)):
            shutil.copy2(item.path, root / f"inputs/dataset_{side}" / Path(item.path).name)
        if presence_sources:
            for side, (source_root, _) in zip(("a", "b"), presence_sources):
                destination = root / "inputs" / f"presence_{side}"
                destination.mkdir()
                shutil.copy2(source_root / "metadata.json", destination / "metadata.json")
                shutil.copy2(source_root / "tables/condition_detection.csv", destination / "condition_detection.csv")
        for side, item, source in zip(("a", "b"), (spec.a, spec.b), projects):
            config_path = Path(source.root) / "project.json"
            if item.source_kind != "external" and config_path.is_file():
                destination = root / "inputs" / f"source_{side}"
                destination.mkdir()
                shutil.copy2(config_path, destination / "project.json")
        if differential_outputs:
            for side, output in zip(("a", "b"), differential_outputs):
                destination = root / "inputs" / f"differential_{side}"
                destination.mkdir()
                output["tables"]["all_results"].to_csv(destination / "all_results.csv", index=False)
                output["tables"]["qualitative_candidates"].to_csv(destination / "qualitative_candidates.csv", index=False)
                (destination / "metadata.json").write_text(json.dumps(output["metadata"], indent=2,
                    default=str) + "\n", encoding="utf-8")
        if spec.mapping_path:
            (root / "inputs/mapping").mkdir()
            shutil.copy2(spec.mapping_path, root / "inputs/mapping" / Path(spec.mapping_path).name)
        for name, frame in tables.items():
            frame.to_csv(root / "tables" / f"{name}.csv", index=False)
        config = asdict(spec)
        for side, sheet in (("a", sheet_a), ("b", sheet_b)):
            config[side]["sheet"] = sheet
            config[side]["alias"] = config[side]["alias"] or f"Dataset {side.upper()}"
        (root / "comparison_config.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
        manifest = {"run_id": identifier, "created_at": now.isoformat(), "status": "Ready",
            "source_projects": {"A": identities[0], "B": identities[1]},
            "input_hashes": {side: sha256(root / f"inputs/dataset_{side}" / Path(item.path).name)
                for side, item in (("a", spec.a), ("b", spec.b))},
            "input_lineages": {"A": sha256(Path(spec.a.path)), "B": sha256(Path(spec.b.path))},
            "summary": summary, "differential": differential_meta, "presence": presence_meta,
            "presence_hashes": {side: sha256(root / "inputs" / f"presence_{side}" / "condition_detection.csv")
                for side in ("a", "b")} if presence_sources else {},
            "presence_metadata_hashes": {side: sha256(root / "inputs" / f"presence_{side}" / "metadata.json")
                for side in ("a", "b")} if presence_sources else {},
            "mapping_sha256": sha256(Path(spec.mapping_path)) if spec.mapping_path else None}
        (root / "comparison_manifest.json").write_text(json.dumps(manifest, indent=2,
            default=str) + "\n", encoding="utf-8")
        _workbook(tables, summary, root / "experiment_comparison.xlsx")
        _bar_graph(f"{config['a']['alias']} vs {config['b']['alias']} - membership counts", {name: len(tables[key]) for name, key in
            (("A only", "a_only"), ("Shared", "shared"), ("B only", "b_only"))},
            root / "graphs/membership.png")
        _overlap_graph({"A only": len(tables["a_only"]), "Shared": len(tables["shared"]),
            "B only": len(tables["b_only"])}, root / "graphs/overlap.png")
        if "qualitative_comparison" in tables:
            _bar_graph("Frozen detection transitions", tables["qualitative_comparison"]
                .transition.value_counts().to_dict(), root / "graphs/detection_transitions.png")
        if "differential_comparison" in tables:
            _bar_graph(f"{config['a']['alias']} vs {config['b']['alias']} - Differential classes", tables["differential_comparison"]
                .comparison_class.value_counts().to_dict(), root / "graphs/differential_patterns.png")
            if spec.comparable_contrasts:
                _matrix_graph(tables["differential_comparison"], root / "graphs/behavior_matrix.png")
                scale_a = differential_meta["A"].get("prepared_scale")
                scale_b = differential_meta["B"].get("prepared_scale")
                quant_a = differential_meta["A"].get("quantification_type")
                quant_b = differential_meta["B"].get("quantification_type")
                if scale_a and scale_a == scale_b and quant_a and quant_a == quant_b:
                    points = _effect_graph(tables["differential_comparison"], root / "graphs/effect_scatter.png",
                        spec.contrast_orientation_b == "reversed")
                    points.to_csv(root / "tables/effect_scatter_data.csv", index=False)
        manifest["output_hashes"] = {str(path.relative_to(root)).replace("\\", "/"): sha256(path)
            for folder in ("inputs", "tables", "graphs") for path in (root / folder).rglob("*") if path.is_file()}
        (root / "comparison_manifest.json").write_text(json.dumps(manifest, indent=2,
            default=str) + "\n", encoding="utf-8")
    except Exception:
        expected_parent = (Path(project.root) / "analyses/experiment_comparison/runs").resolve()
        if root.resolve().parent == expected_parent and root.is_dir():
            shutil.rmtree(root)
        raise
    return root


def list_runs(project) -> list[str]:
    folder = Path(project.root) / "analyses/experiment_comparison/runs"
    return sorted((path.name for path in folder.iterdir() if path.is_dir()) if folder.is_dir()
        else [], reverse=True)


def load_run(project, run_id: str) -> dict:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,100}", str(run_id)):
        raise ComparisonError("Invalid comparison run ID.")
    root = Path(project.root) / "analyses/experiment_comparison/runs" / run_id
    config = json.loads((root / "comparison_config.json").read_text(encoding="utf-8"))
    manifest = json.loads((root / "comparison_manifest.json").read_text(encoding="utf-8"))
    if manifest.get("status") != "Ready":
        raise ComparisonError("Comparison run is not Ready.")
    if config.get("mapping_path"):
        mapping = root / "inputs/mapping" / Path(config["mapping_path"]).name
        if sha256(mapping) != manifest.get("mapping_sha256"):
            raise ComparisonError("Frozen Mapping catalog integrity mismatch.")
    for side in ("a", "b"):
        frozen = root / f"inputs/dataset_{side}" / Path(config[side]["path"]).name
        if sha256(frozen) != manifest["input_hashes"][side]:
            raise ComparisonError(f"Frozen dataset {side.upper()} integrity mismatch.")
    for side, expected in manifest.get("presence_hashes", {}).items():
        if sha256(root / "inputs" / f"presence_{side}" / "condition_detection.csv") != expected:
            raise ComparisonError(f"Frozen Presence run {side.upper()} integrity mismatch.")
    for side, expected in manifest.get("presence_metadata_hashes", {}).items():
        if sha256(root / "inputs" / f"presence_{side}" / "metadata.json") != expected:
            raise ComparisonError(f"Frozen Presence metadata {side.upper()} integrity mismatch.")
    for relative, expected in manifest.get("output_hashes", {}).items():
        candidate = (root / relative).resolve()
        if not candidate.is_relative_to(root.resolve()) or not candidate.is_file() or sha256(candidate) != expected:
            raise ComparisonError("Frozen comparison output integrity mismatch.")
    tables = {}
    for path in (root / "tables").glob("*.csv"):
        try:
            tables[path.stem] = pd.read_csv(path, dtype=str, keep_default_na=False)
        except pd.errors.EmptyDataError:
            tables[path.stem] = pd.DataFrame()
    return {"run_root": root, "config": config, "manifest": manifest, "tables": tables}
