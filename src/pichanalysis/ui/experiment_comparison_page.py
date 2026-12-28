"""Experiment Comparison setup, frozen results, exports and history."""
from __future__ import annotations
from .compact_controls import ActionBar
from .dialog_folders import remembered_save, remembered_directory, remembered_file

import shutil
from pathlib import Path

import pandas as pd
from PySide6.QtCore import Qt, QSortFilterProxyModel, Signal
from PySide6.QtGui import QPixmap, QStandardItem, QStandardItemModel
from PySide6.QtWidgets import (QApplication, QBoxLayout, QCheckBox, QComboBox, QFileDialog, QFormLayout, QGridLayout, QHBoxLayout,
    QInputDialog, QLabel, QLineEdit, QMessageBox, QPushButton, QTabWidget, QTableView,
    QStackedWidget, QTextEdit, QVBoxLayout, QWidget)

from ..core import experiment_comparison as comparison
from ..core.differential_analysis import list_runs as list_differential_runs
from ..core.presence_analysis import list_presence_runs
from ..core.importer import read_table, xlsx_sheets
from .analysis_layout import scrollable_configuration
from .figure_preview import FigurePreview


class FilterProxy(QSortFilterProxyModel):
    def filterAcceptsRow(self, row, parent):
        needle = self.filterRegularExpression().pattern().casefold()
        if not needle:
            return True
        model = self.sourceModel()
        return any(needle in str(model.index(row, column, parent).data() or "").casefold()
            for column in range(model.columnCount()))


class ResultTable(QWidget):
    def __init__(self, name: str):
        super().__init__()
        self.name = name
        self.frame = pd.DataFrame()
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search rows (case-insensitive)")
        self.model = QStandardItemModel()
        self.proxy = FilterProxy()
        self.proxy.setSourceModel(self.model)
        self.table = QTableView()
        self.table.setModel(self.proxy)
        self.table.setSortingEnabled(True)
        self.table.setSelectionBehavior(QTableView.SelectRows)
        self.detail = QTextEdit()
        self.detail.setReadOnly(True)
        self.csv = QPushButton("Export CSV...")
        self.xlsx = QPushButton("Export XLSX...")
        bar = QHBoxLayout()
        bar.addWidget(self.csv)
        bar.addWidget(self.xlsx)
        layout = QVBoxLayout(self)
        layout.addWidget(self.search)
        layout.addWidget(self.table, 1)
        layout.addWidget(QLabel("Selected-row detail"))
        layout.addWidget(self.detail)
        layout.addLayout(bar)
        self.search.textChanged.connect(self.proxy.setFilterFixedString)
        self.table.selectionModel().selectionChanged.connect(self._detail)
        self.csv.clicked.connect(lambda: self._export("csv"))
        self.xlsx.clicked.connect(lambda: self._export("xlsx"))

    def set_frame(self, frame: pd.DataFrame):
        self.frame = frame.copy()
        self.model.clear()
        self.model.setHorizontalHeaderLabels([str(column) for column in frame.columns])
        for _, row in frame.iterrows():
            self.model.appendRow([QStandardItem("" if pd.isna(value) else str(value))
                for value in row])
        self.detail.clear()

    def selected_record(self) -> dict | None:
        selected = self.table.selectionModel().selectedRows()
        if not selected:
            return None
        source = self.proxy.mapToSource(selected[0]).row()
        return self.frame.iloc[source].to_dict() if source < len(self.frame) else None

    def _detail(self):
        record = self.selected_record()
        self.detail.setPlainText("\n".join(f"{key}: {value}" for key, value in record.items())
            if record else "")

    def _export(self, extension: str):
        path, _ = remembered_save(self,"table_export", f"Export {self.name}",
            f"{self.name.replace(' ', '_').lower()}.{extension}",
            "CSV (*.csv)" if extension == "csv" else "Excel workbook (*.xlsx)")
        if not path:
            return
        if extension == "csv":
            self.frame.to_csv(path, index=False)
        else:
            self.frame.to_excel(path, index=False)


class SourceBox(QWidget):
    config_changed = Signal()
    project_changed = Signal()

    def __init__(self, side: str):
        super().__init__()
        self.side = side
        self.project = None
        self.active_project = None
        self.path: Path | None = None
        self.sheet: str | None = None
        self.source_kind = "external"
        self.preview = pd.DataFrame()
        self.alias = QLineEdit(f"Dataset {side}")
        self.location = QLabel("No table selected.")
        self.location.setWordWrap(True)
        self.browse = QPushButton("Select file...")
        self.other_project = QPushButton("Locate another PichAnalysis project...")
        self.active_project_button = QPushButton("Use open project")
        self.project_details = QLabel("Source project: none")
        self.project_details.setWordWrap(True)
        self.current = QPushButton("Use current project dataset")
        self.select_dataset = QPushButton("Select source project dataset...")
        self.frozen = QPushButton("Select frozen run table...")
        self.column = QComboBox()
        self.kind = QComboBox()
        for label, value in (("UniProt", "uniprot"), ("Gene Symbol", "gene_symbol"),
                ("NCBI Gene / Entrez", "entrez"), ("Ensembl Gene", "ensembl_gene"),
                ("Ensembl Protein", "ensembl_protein"), ("RefSeq", "refseq_protein"),
                ("Original ID", "original"), ("Unknown", "unknown")):
            self.kind.addItem(label, value)
        self.inference = QLabel("Suggestions require review and confirmation.")
        self.confirmed = QCheckBox("I confirm this identifier column and type")
        form = QFormLayout(self)
        form.addRow("Alias", self.alias)
        form.addRow("Source", self.location)
        form.addRow("Source project", self.project_details)
        buttons = ActionBar()
        buttons.addWidget(self.browse)
        buttons.addWidget(self.current)
        buttons.addWidget(self.select_dataset)
        buttons.addWidget(self.frozen)
        form.addRow(buttons)
        project_buttons = ActionBar()
        project_buttons.addWidget(self.active_project_button)
        project_buttons.addWidget(self.other_project)
        form.addRow(project_buttons)
        form.addRow("Identifier column", self.column)
        form.addRow("Identifier type", self.kind)
        form.addRow("Suggested configuration", self.inference)
        form.addRow(self.confirmed)
        self.browse.clicked.connect(self._browse)
        self.other_project.clicked.connect(self._other_project)
        self.active_project_button.clicked.connect(self._active_project)
        self.current.clicked.connect(self._current)
        self.select_dataset.clicked.connect(self._select_dataset)
        self.frozen.clicked.connect(self._frozen)
        self.column.currentIndexChanged.connect(lambda: self.confirmed.setChecked(False))
        self.kind.currentIndexChanged.connect(lambda: self.confirmed.setChecked(False))
        self.kind.currentIndexChanged.connect(lambda _index: self.config_changed.emit())

    def set_project(self, project):
        self.active_project = project
        self.set_source_project(project)

    def set_source_project(self, project):
        self.project = project
        self.current.setEnabled(bool(project and project.config.get("input", {}).get("processed_file")))
        self.select_dataset.setEnabled(bool(project))
        self.frozen.setEnabled(bool(project))
        self.path = None
        self.location.setText("No table selected.")
        self.confirmed.setChecked(False)
        if project:
            config = getattr(project, "config", {})
            self.project_details.setText(f"{project.root} | experiment: "
                f"{config.get('experiment', {}).get('name', 'unknown')} | "
                f"dataset: {config.get('input', {}).get('processed_file') or 'none'} | "
                f"organism: {config.get('organism_name') or 'unknown'} "
                f"({config.get('organism_tax_id') or 'unknown tax ID'})")
        else:
            self.project_details.setText("Source project: none")
        self.project_changed.emit()

    def _active_project(self):
        self.set_source_project(self.active_project)

    def _other_project(self):
        path = remembered_directory(self,"project_open", "Select PichAnalysis source project")
        if path:
            from ..core.project import open_project
            try:
                self.set_source_project(open_project(Path(path)))
            except Exception as error:
                QMessageBox.warning(self, "Source project unavailable", str(error))

    def _browse(self):
        path, _ = remembered_file(self,"dataset_import", f"Select dataset {self.side}", "",
            "Tables (*.csv *.tsv *.xlsx)")
        if path:
            self.set_source_project(None)
            self.set_source(Path(path))

    def _current(self):
        if self.project:
            relative = self.project.config.get("input", {}).get("processed_file")
            if relative:
                self.set_source(Path(self.project.root) / relative, source_kind="project")

    def _select_dataset(self):
        if not self.project:
            return
        paths = sorted(path for folder in ("input/processed", "input/original")
            for path in (Path(self.project.root) / folder).glob("*")
            if path.is_file() and path.suffix.lower() in {".csv", ".tsv", ".xlsx"})
        if not paths:
            QMessageBox.information(self, "No project datasets",
                "Import a dataset in the selected source project first.")
            return
        labels = [str(path.relative_to(self.project.root)) for path in paths]
        label, accepted = QInputDialog.getItem(self, "Select source project dataset",
            f"Dataset {self.side}", labels, 0, False)
        if accepted:
            self.set_source(paths[labels.index(label)], source_kind="project")

    def _frozen(self):
        if not self.project:
            return
        choices = {}
        for run_id in comparison.list_runs(self.project):
            try:
                loaded = comparison.load_run(self.project, run_id)
                for side in ("a", "b"):
                    path = loaded["run_root"] / f"inputs/dataset_{side}" / Path(loaded["config"][side]["path"]).name
                    choices[f"Comparison {run_id} / dataset {side.upper()}"] = (path, f"comparison:{run_id}:{side}")
            except Exception:
                continue
        for run_id in list_differential_runs(self.project):
            path = Path(self.project.root) / "analyses/Differential/Statistics/runs" / run_id / "results/differential_results_all.csv"
            if path.is_file():
                choices[f"Differential {run_id} / all results"] = (path, f"differential:{run_id}")
        for run_id in list_presence_runs(self.project):
            path = Path(self.project.root) / "analyses/presence_absence/runs" / run_id / "tables/classification.csv"
            if path.is_file():
                choices[f"Presence {run_id} / classification"] = (path, f"presence:{run_id}")
        if not choices:
            QMessageBox.information(self, "No frozen tables", "No suitable frozen run table is available.")
            return
        label, accepted = QInputDialog.getItem(self, "Select frozen run table",
            f"Dataset {self.side}", list(choices), 0, False)
        if accepted:
            path, kind = choices[label]
            self.set_source(path, source_kind=kind)
    def set_source(self, path: Path, *, source_kind="external", sheet: str | None = None):
        selected = sheet
        if path.suffix.lower() == ".xlsx" and selected is None:
            sheets = xlsx_sheets(path)
            if len(sheets) > 1:
                selected, ok = QInputDialog.getItem(self, "Choose worksheet",
                    f"Dataset {self.side} worksheet", sheets, 0, False)
                if not ok:
                    return
        frame, selected = comparison._read_source(path, selected)
        self.path, self.sheet, self.source_kind, self.preview = path, selected, source_kind, frame
        if source_kind == "external":
            self.project_details.setText("External table | no PichAnalysis project metadata")
        elif self.project and source_kind.startswith("differential:"):
            from ..core.differential_analysis import load_run
            metadata = load_run(self.project, source_kind.split(":", 1)[1])["metadata"]
            self.project_details.setText(f"{self.project.root} | experiment: "
                f"{metadata.get('experiment', {}).get('name', 'unknown')} | "
                f"dataset: {metadata.get('dataset_name') or metadata.get('dataset_id') or 'unknown'} | "
                f"organism: {metadata.get('organism_name') or 'unknown'} | "
                f"method: {metadata.get('statistical_method', 'limma')} | "
                f"{metadata.get('condition_A')} - {metadata.get('condition_B')}")
        elif self.project and source_kind.startswith("presence:"):
            import json
            metadata = json.loads((Path(self.project.root) / "analyses/presence_absence/runs" /
                source_kind.split(":", 1)[1] / "metadata.json").read_text(encoding="utf-8"))
            self.project_details.setText(f"{self.project.root} | Presence run "
                f"{source_kind.split(':', 1)[1]} | conditions: {', '.join(metadata.get('conditions', []))} | "
                f"method: {metadata.get('quantification_type', 'unknown')}")
        self.location.setText(str(path) + (f" | sheet: {selected}" if selected else ""))
        self.column.clear()
        self.column.addItems([str(column) for column in frame.columns])
        guesses = comparison.suggestions(frame)
        preferred = next((name for name, item in guesses.items() if item.get("primary_identifier")), None)
        if preferred:
            self.column.setCurrentText(preferred)
            kind = guesses[preferred].get("identifier_type")
            index = self.kind.findData(kind)
            if index >= 0:
                self.kind.setCurrentIndex(index)
        quantitative = [name for name, item in guesses.items() if item.get("role") == "quantification"]
        self.inference.setText(f"Suggested: {preferred or 'none'} / "
            f"{guesses.get(preferred, {}).get('identifier_type', 'unknown')} | "
            f"Quantification: {', '.join(quantitative) or 'none'}")
        self.confirmed.setChecked(False)
        self.config_changed.emit()

    def spec(self) -> comparison.TableSpec:
        if self.path is None or not self.confirmed.isChecked():
            raise comparison.ComparisonError(f"Confirm dataset {self.side} source, column and type.")
        return comparison.TableSpec(str(self.path), self.column.currentText(),
            self.kind.currentData(), self.sheet, self.alias.text().strip() or f"Dataset {self.side}",
            self.source_kind, str(self.project.root) if self.project and self.source_kind != "external" else None)


class ExperimentComparisonPage(QWidget):
    biological_context_requested = Signal(str, str, str, object)
    derived_target_requested = Signal(object)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if hasattr(self, "source_layout"):
            minimum_width = sum(self.source_layout.itemAt(i).widget().minimumSizeHint().width()
                                for i in range(self.source_layout.count()))
            direction = (QBoxLayout.Direction.LeftToRight if self.width() >= minimum_width + 64
                         else QBoxLayout.Direction.TopToBottom)
            self.source_layout.setDirection(direction)

    def protein_explorer_record(self):
        widget=self._active_result_table()
        return widget.selected_record() if isinstance(widget,ResultTable) else None

    def _active_result_table(self):
        widget=self.tabs.currentWidget() if hasattr(self,"tabs") else None
        if widget is getattr(self,"matrix_page",None) and widget is not None:
            return self.matrix_results.currentWidget()
        return widget

    def __init__(self):
        super().__init__()
        self.project = None
        self.loaded = None
        self.source_a, self.source_b = SourceBox("A"), SourceBox("B")
        self.comparison_type = QComboBox()
        for label, value in (("Original identifier", "original"), ("UniProt", "uniprot"),
                ("Gene Symbol", "gene_symbol"), ("NCBI Gene", "ncbi_gene"),
                ("Ensembl Gene", "ensembl_gene"), ("Ensembl Protein", "ensembl_protein"),
                ("RefSeq", "refseq")):
            self.comparison_type.addItem(label, value)
        self.mapping_path: Path | None = None
        self.mapping_label = QLabel("No mapping selected. Different ID types will require mapping.")
        self.mapping_button = QPushButton("Select persisted Mapping catalog...")
        self.differential_a, self.differential_b = QComboBox(), QComboBox()
        self.presence_a, self.presence_b = QComboBox(), QComboBox()
        self.condition_a_first, self.condition_a_second = QComboBox(), QComboBox()
        self.condition_b_first, self.condition_b_second = QComboBox(), QComboBox()
        self.condition_confirmed = QCheckBox("I confirm the biological correspondence of these conditions")
        self.orientation_b = QComboBox()
        self.orientation_b.addItem("Same biological direction", "same")
        self.orientation_b.addItem("Reversed biological direction", "reversed")
        self.orientation_confirmed = QCheckBox("I confirm this contrast orientation and the matched conditions")
        self.comparable = QCheckBox("These contrasts represent comparable biological directions")
        self.match_a = QCheckBox("Differential run A corresponds to dataset A")
        self.match_b = QCheckBox("Differential run B corresponds to dataset B")
        self.contrasts = QLabel("Select two persisted Differential runs to review their contrasts.")
        self.contrasts.setWordWrap(True)
        self.compare_button = QPushButton("Compare")
        self.storage = QLabel("Comparison destination: open project")
        self.storage.setWordWrap(True)
        self.status = QLabel("Select two independent datasets.")
        self.status.setWordWrap(True)
        setup = QWidget()
        form = QFormLayout(setup)
        sources = QWidget()
        self.source_layout = QBoxLayout(QBoxLayout.Direction.TopToBottom, sources)
        self.source_layout.setContentsMargins(0, 0, 0, 0)
        for title, source in (("Dataset A", self.source_a), ("Dataset B", self.source_b)):
            panel = QWidget()
            panel_layout = QVBoxLayout(panel)
            panel_layout.setContentsMargins(0, 0, 0, 0)
            panel_layout.addWidget(QLabel(title))
            panel_layout.addWidget(source)
            self.source_layout.addWidget(panel, 1)
        form.addRow(sources)
        form.addRow("Comparison identity", self.comparison_type)
        form.addRow("Mapping", self.mapping_label)
        form.addRow(self.mapping_button)
        form.addRow("Presence run A", self.presence_a)
        form.addRow("Presence run B", self.presence_b)
        form.addRow("First matched conditions", self._pair(self.condition_a_first, self.condition_b_first))
        form.addRow("Second matched conditions", self._pair(self.condition_a_second, self.condition_b_second))
        form.addRow(self.condition_confirmed)
        form.addRow("Differential run A", self.differential_a)
        form.addRow("Differential run B", self.differential_b)
        form.addRow("Contrasts", self.contrasts)
        form.addRow(self.match_a)
        form.addRow(self.match_b)
        form.addRow(self.comparable)
        form.addRow("Contrast B orientation", self.orientation_b)
        form.addRow(self.orientation_confirmed)
        def update_differential_options():
            comparing = bool(self.differential_a.currentData() and self.differential_b.currentData())
            for control in (self.match_a, self.match_b, self.comparable, self.orientation_b,
                            self.orientation_confirmed):
                form.setRowVisible(control, comparing)
        self.differential_a.currentIndexChanged.connect(update_differential_options)
        self.differential_b.currentIndexChanged.connect(update_differential_options)
        update_differential_options()
        form.addRow(self.compare_button)
        form.addRow(self.storage)
        form.addRow(self.status)
        self.tabs = QTabWidget()
        self.tabs.addTab(scrollable_configuration(setup, self.compare_button), "Setup")
        self.summary = QLabel("No comparison loaded.")
        self.summary.setWordWrap(True)
        self.tabs.addTab(self.summary, "Summary")
        self.views = {}
        for title, key in (("A only", "a_only"), ("B only", "b_only"),
                ("Shared", "shared"), ("Ambiguous / Unmapped", "ambiguous"),
                ("Detection transitions", "qualitative_comparison"),
                ("Exclusive maintained", "exclusive_maintained"),
                ("Exclusive inverted", "exclusive_inverted"),
                ("Differential behavior", "differential_comparison"),
                ("Not tested", "differential_not_tested"),
                ("Not comparable", "differential_not_comparable")):
            view = ResultTable(title)
            self.views[key] = view
            self.tabs.addTab(view, title)
        self.matrix_page = QWidget()
        matrix_layout = QVBoxLayout(self.matrix_page)
        matrix = QGridLayout()
        matrix.addWidget(QLabel("Dataset A ↓ / Dataset B →"),0,0)
        states = ("Increased","Not significant","Decreased")
        for index,state in enumerate(states,1):
            matrix.addWidget(QLabel(state),index,0)
            matrix.addWidget(QLabel(state),0,index)
        self.matrix_results = QStackedWidget()
        self.matrix_buttons = {}
        for index,(key,(a,b)) in enumerate(comparison.DIFFERENTIAL_SET_KEYS.items()):
            row,column=divmod(index,3)
            view=ResultTable(f"{states[row]} in A / {states[column]} in B")
            self.views[key]=view
            self.matrix_results.addWidget(view)
            button=QPushButton("—")
            button.setAccessibleName(view.name)
            button.setToolTip(view.name)
            button.clicked.connect(lambda _checked=False,v=view:self.matrix_results.setCurrentWidget(v))
            matrix.addWidget(button,row+1,column+1)
            self.matrix_buttons[key]=button
        matrix_layout.addLayout(matrix)
        matrix_layout.addWidget(self.matrix_results,1)
        self.tabs.addTab(self.matrix_page,"Differential matrix")
        for key, (a, b) in comparison.QUALITATIVE_SET_KEYS.items():
            view = ResultTable(f"Detection {a} / {b}")
            self.views[key] = view
            self.tabs.addTab(view, f"Det {a[:3]} / {b[:3]}")
        self.graph = FigurePreview("No graph available.")
        self.graph_choice = QComboBox()
        graph_page = QWidget()
        graph_layout = QVBoxLayout(graph_page)
        graph_layout.addWidget(self.graph_choice)
        graph_layout.addWidget(self.graph, 1)
        self.export_graph = QPushButton("Export displayed figure...")
        graph_layout.addWidget(self.export_graph)
        self.export_graph_data = QPushButton("Export figure data...")
        graph_layout.addWidget(self.export_graph_data)
        self.tabs.addTab(graph_page, "Graphs")
        self.graph_choice.currentIndexChanged.connect(self._show_graph)
        self.export_graph.clicked.connect(self._export_graph)
        self.export_graph_data.clicked.connect(self._export_graph_data)
        exports = QWidget()
        export_layout = QVBoxLayout(exports)
        self.export_workbook = QPushButton("Export consolidated workbook...")
        export_layout.addWidget(self.export_workbook)
        export_layout.addStretch()
        self.tabs.addTab(exports, "Exports")
        history = QWidget()
        history_layout = QVBoxLayout(history)
        self.history = QComboBox()
        self.load_history = QPushButton("Load selected comparison")
        history_layout.addWidget(self.history)
        history_layout.addWidget(self.load_history)
        history_layout.addStretch()
        self.tabs.addTab(history, "History")
        from .functional_comparison_widget import FunctionalComparisonWidget
        self.functional = FunctionalComparisonWidget()
        self.functional.context_requested.connect(self.biological_context_requested.emit)
        self.tabs.addTab(self.functional, "Functional comparison")
        self.derived_set = QComboBox()
        from ..core.derived_set_handoff import DERIVED_SETS, DESTINATIONS
        for key, label in DERIVED_SETS.items():
            self.derived_set.addItem(label, key)
        self.derived_destination = QComboBox()
        for module in DESTINATIONS:
            self.derived_destination.addItem(module.upper() if module != "domains" else "InterPro / Pfam", module)
        self.analyze_set = QPushButton("Analyze this set...")
        self.analyze_set.clicked.connect(self._analyze_derived)
        derived_bar = ActionBar()
        derived_bar.addWidget(QLabel("Derived set"))
        derived_bar.addWidget(self.derived_set)
        derived_bar.addWidget(QLabel("Destination"))
        derived_bar.addWidget(self.derived_destination)
        derived_bar.addWidget(self.analyze_set)
        layout = QVBoxLayout(self)
        layout.addWidget(self.tabs)
        layout.addLayout(derived_bar)
        self.context_button = QPushButton("Biological context...")
        self.context_button.setEnabled(False)
        derived_bar.addWidget(self.context_button)
        self.context_button.clicked.connect(self._open_context)
        self.mapping_button.clicked.connect(self._select_mapping)
        self.source_a.config_changed.connect(self._refresh_identity_options)
        self.source_b.config_changed.connect(self._refresh_identity_options)
        self.source_a.project_changed.connect(self._refresh_source_runs)
        self.source_b.project_changed.connect(self._refresh_source_runs)
        self.compare_button.clicked.connect(self._compare)
        self.export_workbook.clicked.connect(self._export_workbook)
        self.load_history.clicked.connect(self._load_history)
        self.differential_a.currentIndexChanged.connect(self._contrast_text)
        self.differential_b.currentIndexChanged.connect(self._contrast_text)
        self.orientation_b.currentIndexChanged.connect(lambda: self.orientation_confirmed.setChecked(False))
        self.presence_a.currentIndexChanged.connect(lambda: self._presence_conditions("a"))
        self.presence_b.currentIndexChanged.connect(lambda: self._presence_conditions("b"))
        for combo in (self.condition_a_first, self.condition_a_second,
                      self.condition_b_first, self.condition_b_second):
            combo.currentIndexChanged.connect(lambda: self.condition_confirmed.setChecked(False))
        self.comparable.setChecked(False)

    @staticmethod
    def _pair(first, second):
        widget = QWidget()
        layout = QHBoxLayout(widget)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(first)
        layout.addWidget(QLabel("corresponds to"))
        layout.addWidget(second)
        return widget

    def clear_results(self):
        self.loaded = None
        for view in self.views.values():
            view.set_frame(pd.DataFrame())
        for button in self.matrix_buttons.values():
            button.setText("—")
        self.graph_choice.clear()
        self.graph.setText("No graph available.")
        self.tabs.setCurrentIndex(0)

    def set_project(self, project):
        self.project = project
        self.loaded = None
        self.functional.set_comparison(project, None)
        self.mapping_path = None
        self.mapping_label.setText("No mapping selected. Different ID types will require mapping.")
        self.source_a.set_project(project)
        self.source_b.set_project(project)
        self._refresh_source_runs()
        self.condition_confirmed.setChecked(False)
        self.orientation_confirmed.setChecked(False)
        self.comparable.setChecked(False)
        self.match_a.setChecked(False)
        self.match_b.setChecked(False)
        self.orientation_confirmed.setChecked(False)
        self.history.clear()
        if project:
            for run_id in comparison.list_runs(project):
                self.history.addItem(run_id, run_id)
        self._refresh_identity_options()
        self.status.setText("Select two independent datasets." if project else "Open a project.")
        self.storage.setText(f"Comparison stored in open project: {project.root}" if project else
            "Comparison destination: open a project")

    def _refresh_source_runs(self):
        for source, differential, presence in ((self.source_a, self.differential_a, self.presence_a),
                                                (self.source_b, self.differential_b, self.presence_b)):
            differential.clear(); differential.addItem("None", None)
            presence.clear(); presence.addItem("None", None)
            if source.project:
                for run_id in list_differential_runs(source.project):
                    differential.addItem(run_id, run_id)
                for run_id in list_presence_runs(source.project):
                    presence.addItem(run_id, run_id)

    def _refresh_identity_options(self):
        choices = (("Original identifier", "original"), ("UniProt", "uniprot"),
            ("Gene Symbol", "gene_symbol"), ("NCBI Gene", "ncbi_gene"),
            ("Ensembl Gene", "ensembl_gene"), ("Ensembl Protein", "ensembl_protein"),
            ("RefSeq", "refseq"))
        left = comparison.canonical_type(self.source_a.kind.currentData() or "")
        right = comparison.canonical_type(self.source_b.kind.currentData() or "")
        columns = set()
        if self.mapping_path:
            try:
                columns = set(pd.read_csv(self.mapping_path, nrows=0).columns)
            except (OSError, ValueError):
                columns = set()
        def resolvable(source, target):
            return source == target or bool(columns and
                comparison.IDENTITY_COLUMNS.get(source) in columns and
                comparison.IDENTITY_COLUMNS.get(target) in columns)
        previous = self.comparison_type.currentData()
        self.comparison_type.clear()
        if self.source_a.path is not None and self.source_b.path is not None:
            for label, target in choices:
                if target == "original":
                    allowed = left == right
                else:
                    allowed = resolvable(left, target) and resolvable(right, target)
                if allowed:
                    self.comparison_type.addItem(label, target)
        index = self.comparison_type.findData(previous)
        if index >= 0:
            self.comparison_type.setCurrentIndex(index)
    def _select_mapping(self):
        if not self.project:
            return
        default = str(Path(self.project.root) / "mapping/tables/protein_catalog.csv")
        path, _ = remembered_file(self,"auxiliary_import", "Select persisted Mapping catalog",
            default, "CSV (*.csv)")
        if path:
            self.mapping_path = Path(path)
            self.mapping_label.setText(path)
            self._refresh_identity_options()

    def _contrast_text(self):
        if not self.project:
            return
        from ..core.differential_analysis import load_run
        lines = []
        for side, source, combo in (("A", self.source_a, self.differential_a),
                                     ("B", self.source_b, self.differential_b)):
            if combo.currentData():
                try:
                    meta = load_run(source.project, combo.currentData())["metadata"]
                    lines.append(f"Run {side}: {meta.get('condition_A', '?')} − "
                        f"{meta.get('condition_B', '?')} | {meta.get('comparison_direction', 'Condition A - Condition B')} | "
                        f"{meta.get('statistical_method', 'limma')} / {meta.get('significance_metric', 'fdr')} | "
                        f"threshold {meta.get('fdr_threshold', '?')} | effect {meta.get('minimum_absolute_effect', '?')}")
                except Exception as error:
                    lines.append(f"Run {side}: unavailable ({error})")
        self.contrasts.setText("\n".join(lines) if lines else "No Differential runs selected.")
        self.comparable.setChecked(False)
        self.match_a.setChecked(False)
        self.match_b.setChecked(False)

    def _presence_conditions(self, side):
        import json
        selected = self.presence_a if side == "a" else self.presence_b
        first = self.condition_a_first if side == "a" else self.condition_b_first
        second = self.condition_a_second if side == "a" else self.condition_b_second
        for combo in (first, second):
            combo.clear()
        source = self.source_a if side == "a" else self.source_b
        if source.project and selected.currentData():
            path = Path(source.project.root) / "analyses/presence_absence/runs" / selected.currentData() / "metadata.json"
            try:
                names = json.loads(path.read_text(encoding="utf-8"))["conditions"]
                first.addItems(names); second.addItems(names)
                if second.count() > 1:
                    second.setCurrentIndex(1)
            except (OSError, ValueError, KeyError):
                pass
        self.condition_confirmed.setChecked(False)

    def _compare(self):
        if not self.project:
            return
        self.status.setText("Comparing the selected datasets…")
        self.status.repaint()
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            spec = comparison.ComparisonSpec(self.source_a.spec(), self.source_b.spec(),
                self.comparison_type.currentData(), str(self.mapping_path) if self.mapping_path else None,
                self.differential_a.currentData(), self.differential_b.currentData(),
                self.comparable.isChecked(), self.match_a.isChecked(), self.match_b.isChecked(),
                self.orientation_b.currentData(), self.presence_a.currentData(), self.presence_b.currentData(),
                self.condition_a_first.currentText(), self.condition_a_second.currentText(),
                self.condition_b_first.currentText(), self.condition_b_second.currentText(),
                self.condition_confirmed.isChecked(), self.orientation_confirmed.isChecked())
            root = comparison.compare(self.project, spec)
            self._display(comparison.load_run(self.project, root.name))
            self.history.insertItem(0, root.name, root.name)
            self.status.setText(f"Comparison ready: {root.name}")
        except Exception as error:
            self.status.setText(str(error))
            QMessageBox.warning(self, "Comparison unavailable", str(error))
        finally:
            QApplication.restoreOverrideCursor()

    def _display(self, loaded):
        self.loaded = loaded
        self.functional.set_comparison(self.project, loaded["run_root"].name)
        summary = loaded["manifest"]["summary"]
        aliases = loaded["config"]
        lines = [f"{aliases['a']['alias']} vs {aliases['b']['alias']}",
            *(f"{name}: {value}" for name, value in summary.items())]
        differential = loaded["manifest"].get("differential") or {}
        presence = loaded["manifest"].get("presence") or {}
        if presence:
            for side in ("A", "B"):
                metadata = presence.get(side) or {}
                lines.append(f"Presence {side}: {aliases.get('presence_' + side.lower())} | "
                    f"{metadata.get('quantification_type', '?')} | "
                    f"{metadata.get('rule_mode', '?')} {metadata.get('rule_value', '?')} | "
                    f"threshold {metadata.get('threshold', '?')} | "
                    f"zero is missing: {metadata.get('zero_is_missing', '?')}")
        if differential:
            lines.append(f"Comparable contrasts confirmed: {bool(aliases.get('comparable_contrasts'))}")
            for side in ("A", "B"):
                metadata = differential.get(side) or {}
                lines.append(f"Differential {side}: {aliases.get('differential_' + side.lower())} | "
                    f"{metadata.get('condition_A', '?')} - {metadata.get('condition_B', '?')} | "
                    f"{metadata.get('comparison_direction', 'Condition A - Condition B')} | "
                    f"{metadata.get('statistical_method', 'limma')} / {metadata.get('significance_metric', 'fdr')}")
            if differential.get("method_comparison_warning"):
                lines.append(differential["method_comparison_warning"])
            if differential.get("parameter_differences"):
                lines.append("Differing parameters: " + ", ".join(differential["parameter_differences"]))
            lines.append("These descriptive classes do not test experiment-by-treatment interaction.")
        self.summary.setText("\n".join(lines))
        for key, view in self.views.items():
            if key in self.matrix_buttons:
                frame=loaded["tables"].get(key)
                self.matrix_buttons[key].setText(str(len(frame)) if frame is not None else "—")
            if key == "ambiguous":
                parts = []
                for name, side in (("ambiguous", "Ambiguous"), ("unmapped_a", "Unmapped A"),
                                   ("unmapped_b", "Unmapped B")):
                    frame = loaded["tables"].get(name, pd.DataFrame()).copy()
                    if not frame.empty:
                        frame.insert(0, "category", side)
                        parts.append(frame)
                view.set_frame(pd.concat(parts, ignore_index=True) if parts else pd.DataFrame())
            else:
                view.set_frame(loaded["tables"].get(key, pd.DataFrame()))
        self.graph_choice.clear()
        for name, filename in (("Membership counts", "membership.png"),
                ("Membership overlap", "overlap.png"),
                ("Detection transitions", "detection_transitions.png"),
                ("Differential patterns", "differential_patterns.png"),
                ("Behavior matrix", "behavior_matrix.png"),
                ("Effect scatter", "effect_scatter.png")):
            path = loaded["run_root"] / "graphs" / filename
            if path.is_file():
                self.graph_choice.addItem(name, str(path))
        self._show_graph()
        self.context_button.setEnabled(any(str(loaded["config"][side].get("source_kind", "")).startswith("differential:") or (loaded["config"].get(f"differential_{side}") and loaded["config"].get(f"differential_match_{side}")) for side in ("a", "b")))
        self.tabs.setCurrentIndex(1)

    def _show_graph(self):
        path = self.graph_choice.currentData()
        self.graph.setPixmap(QPixmap(path) if path else QPixmap())
    def _export_graph(self):
        source = self.graph_choice.currentData()
        if not source:
            return
        target, _ = remembered_save(self,"graph_export", "Export figure", Path(source).name,
            "PNG image (*.png)")
        if target:
            shutil.copy2(source, target)
    def _export_graph_data(self):
        if not self.loaded or not self.graph_choice.currentData():
            return
        key = {"membership.png": "membership_counts", "overlap.png": "membership_counts",
            "detection_transitions.png": "detection_transition_counts",
            "differential_patterns.png": "differential_counts",
            "behavior_matrix.png": "behavior_matrix",
            "effect_scatter.png": "effect_scatter_data"}.get(Path(self.graph_choice.currentData()).name)
        if not key:
            return
        source = self.loaded["run_root"] / "tables" / f"{key}.csv"
        if not source.is_file():
            return
        target, _ = remembered_save(self,"table_export", "Export figure data", source.name,
            "CSV table (*.csv)")
        if target:
            shutil.copy2(source, target)
    def _open_context(self):
        if not self.loaded:
            return
        widget = self._active_result_table()
        if not isinstance(widget, ResultTable):
            QMessageBox.information(self, "Choose a protein", "Select a comparison table row first.")
            return
        record = widget.selected_record()
        if not record or not record.get("comparison_entity"):
            QMessageBox.information(self, "Choose a protein", "Select a comparison entity first.")
            return
        options = {}
        for side in ("a", "b"):
            source = self.loaded["config"][side]
            kind = str(source.get("source_kind", ""))
            present = str(record.get(f"{side.upper()}_present", "True")).lower() != "false"
            if not present:
                continue
            run_id = kind.split(":", 1)[1] if kind.startswith("differential:") else (
                self.loaded["config"].get(f"differential_{side}")
                if self.loaded["config"].get(f"differential_match_{side}") else None)
            if run_id:
                options[f"Dataset {side.upper()} - {source.get('alias', '')}"] = run_id
        if not options:
            QMessageBox.information(self, "Biological context unavailable",
                "The selected entity has no safely identified Differential source side.")
            return
        label, accepted = QInputDialog.getItem(self, "Choose context side",
            "Open Biological Context from", list(options), 0, False)
        if accepted:
            self.biological_context_requested.emit("differential", options[label],
                str(record["comparison_entity"]), None)
    def _load_history(self):
        if not self.project or not self.history.currentData():
            return
        try:
            self._display(comparison.load_run(self.project, self.history.currentData()))
            self.status.setText(f"Historical comparison loaded: {self.history.currentData()}")
        except Exception as error:
            QMessageBox.warning(self, "Historical comparison unavailable", str(error))

    def _export_workbook(self):
        if not self.loaded:
            return
        source = self.loaded["run_root"] / "experiment_comparison.xlsx"
        target, _ = remembered_save(self,"table_export", "Export consolidated workbook",
            source.name, "Excel workbook (*.xlsx)")
        if target:
            shutil.copy2(source, target)

    def _analyze_derived(self):
        if not self.project or not self.loaded:
            QMessageBox.information(self, "No comparison", "Load a comparison first.")
            return
        from ..core.derived_set_handoff import prepare
        try:
            handoff = prepare(self.project, self.loaded["run_root"].name,
                self.derived_set.currentData(), self.derived_destination.currentData())
        except Exception as error:
            QMessageBox.warning(self, "Target unavailable", str(error))
            return
        self.derived_target_requested.emit(handoff)
