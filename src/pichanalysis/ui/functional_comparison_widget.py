"""Functional comparison embedded in Experiment Comparison."""
from __future__ import annotations
from .compact_controls import ActionBar
from .dialog_folders import remembered_directory, remembered_save

import json
import shutil
from pathlib import Path

import pandas as pd
from PySide6.QtCore import Signal, Qt
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QApplication, QComboBox, QFileDialog, QGridLayout, QHBoxLayout, QLabel,
    QMessageBox, QPushButton, QTabWidget, QVBoxLayout, QWidget)

from ..core import functional_comparison as functional
from .figure_preview import FigurePreview


LABELS = {"go": "GO", "kegg": "KEGG", "reactome": "Reactome",
    "mitocarta": "MitoCarta", "mtdna": "mtDNA Evidence", "domains": "InterPro / Pfam",
    "complexes": "Complexes", "string": "STRING"}


class ModulePanel(QWidget):
    context_requested = Signal(str, str, str, object)
    changed = Signal()

    def protein_explorer_record(self):
        if not hasattr(self,"result_tabs") or self.result_tabs.currentWidget() is not self.views.get("members"):
            return None
        record=self.views["members"].selected_record()
        if not record or not record.get("member_id"):return None
        return {**record,"original_identifier":record["member_id"],
                "membership_role":"functional_comparison_member","functional_module":self.module}

    def __init__(self, module: str):
        super().__init__()
        # Import at construction time to reuse 20B's sortable/searchable table
        # without introducing an import cycle with its containing page.
        from .experiment_comparison_page import ResultTable
        self.module = module
        self.project = None
        self.source_projects = {"A": None, "B": None}
        self.comparison_run_id = None
        self.loaded = None
        self.run_a, self.run_b = QComboBox(), QComboBox()
        self.source_labels = {side: QLabel("Open project") for side in ("A", "B")}
        self.source_buttons = {side: QPushButton(f"Locate source project {side}...") for side in ("A", "B")}
        self.compare_button = QPushButton("Compare selected runs")
        self.history = QComboBox()
        self.load_button = QPushButton("Load functional comparison")
        self.warning = QLabel(f"No {LABELS[module]} comparison configured.")
        self.warning.setWordWrap(True)
        self.unit = QComboBox()
        self.views = {}
        result_tabs = QTabWidget()
        self.result_tabs = result_tabs
        for title, key in (("Master", "master"), ("A only", "a_only"),
                ("B only", "b_only"), ("Shared", "shared"), ("Enrichment", "enrichment"), ("Members", "members")):
            view = ResultTable(f"{LABELS[module]} {title}")
            result_tabs.addTab(view, title)
            self.views[key] = view
        self.graph = FigurePreview("No comparison figure.")
        result_tabs.addTab(self.graph, "Figure")
        self.export_workbook = QPushButton("Export functional workbook...")
        self.context_a = QPushButton("Open A biological context")
        self.context_b = QPushButton("Open B biological context")
        self.context_a.setEnabled(False)
        self.context_b.setEnabled(False)
        controls = QGridLayout()
        for row, (side,combo) in enumerate((("A",self.run_a),("B",self.run_b))):
            self.source_labels[side].setWordWrap(True)
            controls.addWidget(QLabel(f"Source {side}"),row,0)
            controls.addWidget(self.source_labels[side],row,1)
            controls.addWidget(self.source_buttons[side],row,2)
            controls.addWidget(combo,row,3)
        controls.setColumnStretch(1,1)
        history_bar = ActionBar()
        history_bar.addWidget(QLabel("History"))
        history_bar.addWidget(self.history)
        history_bar.addWidget(self.load_button)
        history_bar.addWidget(self.compare_button)
        unit_bar = ActionBar()
        unit_bar.addWidget(QLabel("Comparable unit"))
        unit_bar.addWidget(self.unit)
        unit_bar.addWidget(self.context_a)
        unit_bar.addWidget(self.context_b)
        layout = QVBoxLayout(self)
        layout.addLayout(controls)
        layout.addLayout(history_bar)
        layout.addWidget(self.warning)
        layout.addLayout(unit_bar)
        layout.addWidget(result_tabs, 1)
        layout.addWidget(self.export_workbook,0,Qt.AlignmentFlag.AlignLeft)
        self.compare_button.clicked.connect(self._compare)
        for side in ("A", "B"):
            self.source_buttons[side].clicked.connect(lambda _checked=False, selected=side: self._choose_project(selected))
        self.load_button.clicked.connect(self._load_selected)
        self.unit.currentIndexChanged.connect(self._show_unit)
        self.export_workbook.clicked.connect(self._export_workbook)
        self.context_a.clicked.connect(lambda: self._open_context("A"))
        self.context_b.clicked.connect(lambda: self._open_context("B"))

    def set_comparison(self, project, comparison_run_id: str | None):
        self.project = project
        self.comparison_run_id = comparison_run_id
        self.loaded = None
        for view in self.views.values():
            view.set_frame(pd.DataFrame())
        self.graph.setText("No comparison figure.")
        self.unit.clear()
        self.run_a.clear()
        self.run_b.clear()
        self.history.clear()
        self.run_a.addItem("Select run A", None)
        self.run_b.addItem("Select run B", None)
        self.source_projects = {"A": project, "B": project}
        if project and comparison_run_id:
            try:
                from ..core.experiment_comparison import load_run as load_comparison, source_project
                config = load_comparison(project, comparison_run_id)["config"]
                for side in ("A", "B"):
                    source_path = config[side.lower()].get("source_project")
                    if source_path:
                        self.source_projects[side] = source_project(project, source_path)
            except Exception as error:
                self.warning.setText(f"Source project unavailable: {error}")
                self.source_projects = {"A": None, "B": None}
            self._refresh_runs()
            for run_id in functional.list_functional_runs(project, comparison_run_id, self.module):
                self.history.addItem(run_id, run_id)
            selected_path = Path(project.root) / "analyses/experiment_comparison/runs" / comparison_run_id / \
                "functional/selected.json"
            if selected_path.is_file():
                try:
                    selected = json.loads(selected_path.read_text(encoding="utf-8")).get(self.module)
                    if selected:
                        self._display(functional.load_functional(project, comparison_run_id,
                            self.module, selected))
                        index = self.history.findData(selected)
                        if index >= 0:
                            self.history.setCurrentIndex(index)
                except (OSError, ValueError, KeyError, functional.FunctionalComparisonError):
                    self.warning.setText("Saved functional selection is incomplete or unavailable.")
        if self.loaded is None:
            self.warning.setText(f"No {LABELS[self.module]} comparison configured.")
            for view in self.views.values():
                view.set_frame(pd.DataFrame())
        self.compare_button.setEnabled(bool(project and comparison_run_id))
        if not self.loaded:
            self.context_a.setEnabled(False)
            self.context_b.setEnabled(False)

    def _refresh_runs(self):
        for side, combo in (("A", self.run_a), ("B", self.run_b)):
            combo.clear(); combo.addItem(f"Select run {side}", None)
            source = self.source_projects[side]
            self.source_labels[side].setText(f"{side}: {source.root}" if source else f"{side}: unavailable")
            if source:
                try:
                    for run_id in functional.list_source_runs(source, self.module):
                        combo.addItem(run_id, run_id)
                except Exception as error:
                    self.warning.setText(f"Could not list {side} runs: {error}")

    def _choose_project(self, side):
        path = remembered_directory(self,"project_open", f"Select functional source project {side}")
        if path:
            from ..core.project import open_project
            try:
                self.source_projects[side] = open_project(Path(path))
                self._refresh_runs()
            except Exception as error:
                QMessageBox.warning(self, "Source project unavailable", str(error))

    def _remember(self, run_id: str):
        root = Path(self.project.root) / "analyses/experiment_comparison/runs" / \
            self.comparison_run_id / "functional"
        root.mkdir(parents=True, exist_ok=True)
        path = root / "selected.json"
        selected = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
        selected[self.module] = run_id
        temporary = path.with_suffix(".json.tmp")
        temporary.write_text(json.dumps(selected, indent=2) + "\n", encoding="utf-8")
        temporary.replace(path)

    def _compare(self):
        if not self.project or not self.comparison_run_id:
            return
        if not self.run_a.currentData() or not self.run_b.currentData():
            self.warning.setText("Select both persisted runs explicitly.")
            return
        self.warning.setText("Comparing frozen functional results…")
        self.warning.repaint()
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            root = functional.compare(self.project, functional.FunctionalSpec(
                self.comparison_run_id, self.module,
                self.run_a.currentData(), self.run_b.currentData(),
                str(self.source_projects["A"].root), str(self.source_projects["B"].root)))
            self.history.insertItem(0, root.name, root.name)
            self._remember(root.name)
            self._display(functional.load_functional(self.project, self.comparison_run_id,
                self.module, root.name))
            self.changed.emit()
        except Exception as error:
            self.warning.setText(str(error))
            QMessageBox.warning(self, "Functional comparison unavailable", str(error))
        finally:
            QApplication.restoreOverrideCursor()

    def _load_selected(self):
        if not self.project or not self.history.currentData():
            return
        try:
            self._display(functional.load_functional(self.project, self.comparison_run_id,
                self.module, self.history.currentData()))
            self._remember(self.history.currentData())
            self.changed.emit()
        except Exception as error:
            self.warning.setText(str(error))
            QMessageBox.warning(self, "Functional history unavailable", str(error))

    def _display(self, result):
        self.loaded = result
        config = result["config"]
        self.warning.setText(f"A: {config['run_a']} | snapshot: {config.get('snapshot_A') or 'not recorded'}\n"
            f"B: {config['run_b']} | snapshot: {config.get('snapshot_B') or 'not recorded'}\n"
            f"Source A: {config.get('source_projects', {}).get('A', {}).get('source_root', 'open project')}\n"
            f"Source B: {config.get('source_projects', {}).get('B', {}).get('source_root', 'open project')}\n"
            f"Experiment A: {config.get('source_projects', {}).get('A', {}).get('experiment', {}).get('name', 'unknown')} | "
            f"dataset: {config.get('source_projects', {}).get('A', {}).get('dataset') or 'unknown'} | "
            f"organism: {config.get('source_projects', {}).get('A', {}).get('organism_name') or 'unknown'}\n"
            f"Experiment B: {config.get('source_projects', {}).get('B', {}).get('experiment', {}).get('name', 'unknown')} | "
            f"dataset: {config.get('source_projects', {}).get('B', {}).get('dataset') or 'unknown'} | "
            f"organism: {config.get('source_projects', {}).get('B', {}).get('organism_name') or 'unknown'}\n"
            f"Conditions A: {config.get('source_metadata_A', {}).get('conditions', 'not recorded')} | "
            f"conditions B: {config.get('source_metadata_B', {}).get('conditions', 'not recorded')}\n"
            f"Parameters A: {config['parameters']['A']}\nParameters B: {config['parameters']['B']}\n"
            + "\n".join(config.get("warnings", [])))
        self.run_a.setCurrentIndex(self.run_a.findData(config["run_a"]))
        self.run_b.setCurrentIndex(self.run_b.findData(config["run_b"]))
        self.unit.clear()
        for unit in result["manifest"]["units"]:
            self.unit.addItem(unit, unit)
        self._show_unit()
        for side, button in (("A", self.context_a), ("B", self.context_b)):
            source_root = config.get("source_projects", {}).get(side, {}).get("source_root")
            button.setEnabled(self.module in {"kegg", "reactome", "string"} and
                (not source_root or Path(source_root).resolve() == Path(self.project.root).resolve()))

    def _show_unit(self):
        if not self.loaded or not self.unit.currentData():
            return
        unit = self.unit.currentData()
        tables = self.loaded["tables"][unit]
        for name, view in self.views.items():
            view.set_frame(tables[name])
        slug = "_".join(unit.lower().split())
        path = self.loaded["root"] / slug / "counts.png"
        self.graph.setPixmap(QPixmap(str(path)) if path.is_file() else QPixmap())

    def _selected_entity(self):
        view = self.result_tabs.currentWidget()
        if view not in (self.views[key] for key in ("master", "shared", "a_only", "b_only")):
            return None
        record = view.selected_record()
        return record if record and record.get("entity_id") else None

    def _open_context(self, side: str):
        if not self.loaded:
            return
        record = self._selected_entity()
        if not record:
            QMessageBox.information(self, "Choose a result", "Select a result row first.")
            return
        if str(record.get(f"present_{side}", "False")).lower() != "true":
            QMessageBox.information(self, "Not present", f"This result is not present in dataset {side}.")
            return
        config = self.loaded["config"]
        self.context_requested.emit(self.module, config[f"run_{side.lower()}"],
            str(record["entity_id"]), None)

    def _export_workbook(self):
        if not self.loaded:
            return
        source = self.loaded["root"] / "functional_comparison.xlsx"
        target, _ = remembered_save(self,"table_export", "Export functional workbook",
            source.name, "Excel workbook (*.xlsx)")
        if target:
            shutil.copy2(source, target)


class FunctionalComparisonWidget(QWidget):
    context_requested = Signal(str, str, str, object)

    def __init__(self):
        super().__init__()
        self.project = None
        self.comparison_run_id = None
        self.tabs = QTabWidget()
        self.overview = QLabel("No functional comparisons configured.")
        self.overview.setWordWrap(True)
        self.tabs.addTab(self.overview, "Overview")
        self.panels = {}
        for module in functional.MODULES:
            panel = ModulePanel(module)
            panel.context_requested.connect(self.context_requested)
            panel.changed.connect(self._overview)
            self.panels[module] = panel
            self.tabs.addTab(panel, LABELS[module])
        layout = QVBoxLayout(self)
        layout.addWidget(self.tabs)

    def set_comparison(self, project, comparison_run_id: str | None):
        self.project = project
        self.comparison_run_id = comparison_run_id
        for panel in self.panels.values():
            panel.set_comparison(project, comparison_run_id)
        self._overview()

    def _overview(self):
        rows = []
        for module, panel in self.panels.items():
            if panel.loaded:
                counts = panel.loaded["manifest"]["counts"]
                parts = []
                for unit, values in counts.items():
                    frame = panel.loaded["tables"][unit]["master"]
                    enriched = {label: int((frame.comparison_class == label).sum()) for label in
                        ("Enriched only in A", "Enriched only in B", "Enriched in both")}
                    parts.append(f"{unit} — A only {values['A only']}, shared {values['Shared']}, B only {values['B only']}"
                        + (f"; enriched only A {enriched['Enriched only in A']}, only B {enriched['Enriched only in B']}, both {enriched['Enriched in both']}"
                            if any(enriched.values()) else ""))
                rows.append(f"{LABELS[module]}: " + "; ".join(parts))
            else:
                rows.append(f"No {LABELS[module]} comparison configured.")
        self.overview.setText("\n".join(rows))
