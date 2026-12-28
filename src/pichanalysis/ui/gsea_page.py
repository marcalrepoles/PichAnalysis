"""Preranked GSEA configuration and frozen run browser."""
from __future__ import annotations
from .dialog_folders import remembered_directory, remembered_save
from .analysis_layout import scrollable_configuration

from pathlib import Path

import pandas as pd

from PySide6.QtCore import QThread, Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QLineEdit,
    QFormLayout, QHBoxLayout, QLabel, QMessageBox, QPushButton, QSpinBox,
    QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

from ..core.gsea_analysis import (COLLECTIONS, GSEAParameters, compare_runs, leading_edge_handoff,
                                  list_runs, load_run, plot_comparison, plot_enrichment,
                                  plot_summary, prepare, run)
from ..core.mapping_analysis import new_run_id
from ..core.r_runtime import RRuntime


class GSEAWorker(QThread):
    succeeded = Signal(object)
    failed = Signal(str)

    def __init__(self, project, manager, runtime, parameters):
        super().__init__()
        self.project, self.manager, self.runtime, self.parameters = project, manager, runtime, parameters

    def run(self):
        try:
            self.succeeded.emit(run(self.project, self.manager, self.runtime, new_run_id(), self.parameters))
        except Exception as error:
            self.failed.emit(str(error))


class GSEAPage(QWidget):
    derived_target_requested = Signal(object)
    def __init__(self, manager, runtime=None):
        super().__init__()
        self.manager, self.runtime, self.project, self.current, self.worker = manager, runtime or RRuntime(), None, None, None
        self.comparison_root = None
        self.tabs = QTabWidget()
        config = QWidget(); form = QFormLayout(config)
        self.run_choice = QComboBox(); self.metric = QComboBox()
        self.metric.addItems(["Method t statistic", "log2FC", "Signed -log10(method p-value)"])
        self.strategy = QComboBox()
        self.strategy.addItems(["Unique genes only", "Maximum absolute statistic", "Median statistic"])
        form.addRow("Differential run", self.run_choice)
        form.addRow("Ranking metric", self.metric)
        form.addRow("Repeated gene strategy", self.strategy)
        self.collections = {}
        row = QHBoxLayout()
        for name in COLLECTIONS:
            box = QCheckBox(name.replace("_", " ")); box.setChecked(True)
            self.collections[name] = box; row.addWidget(box)
        form.addRow("Collections", row)
        self.go_evidence = QLineEdit()
        self.go_evidence.setPlaceholderText("All evidence codes, or comma-separated codes such as EXP,IDA")
        form.addRow("GO evidence codes", self.go_evidence)
        self.minimum = QSpinBox(); self.minimum.setRange(1, 100000); self.minimum.setValue(15)
        self.maximum = QSpinBox(); self.maximum.setRange(1, 100000); self.maximum.setValue(500)
        self.fdr = QDoubleSpinBox(); self.fdr.setRange(.000001, 1); self.fdr.setDecimals(6); self.fdr.setValue(.05)
        self.weight = QDoubleSpinBox(); self.weight.setRange(0, 10); self.weight.setValue(1)
        self.seed = QSpinBox(); self.seed.setRange(0, 2147483647); self.seed.setValue(12345)
        for name, widget in (("Minimum set size", self.minimum), ("Maximum set size", self.maximum),
                             ("FDR threshold", self.fdr), ("Weighting exponent", self.weight),
                             ("Random seed", self.seed)):
            form.addRow(name, widget)
        self.preview_button = QPushButton("Preview ranking")
        self.run_button = QPushButton("Run GSEA")
        self.preview_button.clicked.connect(self.preview)
        self.run_button.clicked.connect(self.execute)
        form.addRow(self.preview_button)
        self.summary = QLabel("Select a differential run and review the ranking before execution.")
        self.summary.setWordWrap(True); form.addRow(self.summary)
        self.preview_table = QTableWidget(); form.addRow(self.preview_table)
        self.excluded_table = QTableWidget(); form.addRow("Excluded entities and reasons", self.excluded_table)
        self.tabs.addTab(scrollable_configuration(config, self.run_button), "Configure")
        results = QWidget(); layout = QVBoxLayout(results)
        self.history = QComboBox(); self.history.currentTextChanged.connect(self.show_run)
        layout.addWidget(self.history)
        self.search = QLineEdit(); self.search.setPlaceholderText("Filter gene sets by ID, name or status")
        self.search.textChanged.connect(self.filter_results); layout.addWidget(self.search)
        self.result_table = QTableWidget(); self.result_table.setSortingEnabled(True)
        self.result_table.itemSelectionChanged.connect(self.show_selected_members)
        layout.addWidget(self.result_table)
        self.members = QLabel("Select a gene set to inspect its members and leading edge.")
        self.members.setWordWrap(True); layout.addWidget(self.members)
        self.member_table=QTableWidget();layout.addWidget(self.member_table)
        self.export_choice = QComboBox()
        self.export_choice.addItems(["results", "ranking", "mapping", "excluded", "gene_sets"])
        layout.addWidget(self.export_choice)
        self.export_button = QPushButton("Export selected GSEA table CSV")
        self.export_button.clicked.connect(self.export_results); layout.addWidget(self.export_button)
        self.plot_button = QPushButton("Plot selected enrichment curve")
        self.plot_button.clicked.connect(self.plot_selected); layout.addWidget(self.plot_button)
        self.summary_plots_button = QPushButton("Export NES bar and dot plots")
        self.summary_plots_button.clicked.connect(self.export_plots); layout.addWidget(self.summary_plots_button)
        self.destination = QComboBox()
        self.destination.addItems(["go", "kegg", "reactome", "mitocarta", "mtdna",
                                   "domains", "string", "complexes"])
        layout.addWidget(self.destination)
        self.handoff_button = QPushButton("Review leading edge as target")
        self.handoff_button.clicked.connect(self.handoff_selected); layout.addWidget(self.handoff_button)
        layout.addWidget(QLabel("Positive and negative enrichment do not establish pathway activation or inhibition."))
        self.tabs.addTab(results, "Results and history")
        comparison = QWidget(); compare_form = QFormLayout(comparison)
        self.source_a = QLineEdit(); self.source_b = QLineEdit()
        self.source_a.setPlaceholderText("Current project, or select another project")
        self.source_b.setPlaceholderText("Current project, or select another project")
        self.compare_run_a = QComboBox(); self.compare_run_b = QComboBox()
        for side, source, run_choice in (("A", self.source_a, self.compare_run_a),
                                         ("B", self.source_b, self.compare_run_b)):
            browse = QPushButton(f"Browse project {side}")
            browse.clicked.connect(lambda _=False, widget=source: self.browse_project(widget))
            refresh = QPushButton("Load runs")
            refresh.clicked.connect(lambda _=False, widget=source, combo=run_choice: self.load_source_runs(widget, combo))
            controls = QHBoxLayout(); controls.addWidget(source); controls.addWidget(browse); controls.addWidget(refresh)
            compare_form.addRow(f"Source project {side}", controls)
            compare_form.addRow(f"GSEA run {side}", run_choice)
        self.confirm_biology = QCheckBox("I confirm corresponding biological conditions")
        self.confirm_orientation = QCheckBox("I confirm contrast orientation")
        self.reverse_b = QCheckBox("Reverse the direction of B for comparison")
        compare_form.addRow(self.confirm_biology); compare_form.addRow(self.confirm_orientation)
        compare_form.addRow(self.reverse_b)
        self.compare_button = QPushButton("Compare frozen GSEA runs")
        self.compare_button.clicked.connect(self.compare)
        compare_form.addRow(self.compare_button)
        self.compare_note = QLabel("Comparison is stored in the currently open project. "
            "External projects remain read-only. Different significance does not test an interaction.")
        self.compare_note.setWordWrap(True); compare_form.addRow(self.compare_note)
        self.comparison_history = QComboBox()
        self.comparison_history.currentTextChanged.connect(self.show_comparison)
        compare_form.addRow("Comparison history", self.comparison_history)
        self.compare_table = QTableWidget(); compare_form.addRow(self.compare_table)
        self.compare_export = QPushButton("Export comparison table CSV")
        self.compare_export.clicked.connect(self.export_comparison)
        compare_form.addRow(self.compare_export)
        self.compare_plot_button = QPushButton("Export comparable NES scatter plot")
        self.compare_plot_button.clicked.connect(self.export_comparison_plot)
        compare_form.addRow(self.compare_plot_button)
        self.tabs.addTab(comparison, "GSEA comparison")
        outer = QVBoxLayout(self); outer.addWidget(self.tabs)

    def clear_results(self):
        self.current = self.comparison_root = None
        for table in (self.result_table, self.preview_table, self.excluded_table, self.member_table, self.compare_table):
            table.setRowCount(0)
        self.summary.setText("Select a differential run and review the ranking before execution.")
        self.members.setText("Select a gene set to inspect its members and leading edge.")
        self.compare_note.setText("Comparison is stored in the currently open project.")

    def set_project(self, project):
        self.project = project; self.current = None
        self.run_choice.clear(); self.history.clear()
        self.compare_run_a.clear(); self.compare_run_b.clear()
        self.source_a.clear(); self.source_b.clear()
        self.comparison_history.clear()
        if project:
            from ..core.differential_analysis import list_runs as differential_runs
            self.run_choice.addItems(differential_runs(project))
            self.history.addItems(list_runs(project))
            self.compare_run_a.addItems(list_runs(project)); self.compare_run_b.addItems(list_runs(project))
            folder = Path(project.root) / "analyses/GSEA/comparisons"
            if folder.is_dir():
                self.comparison_history.addItems(sorted((path.name for path in folder.iterdir()
                    if path.is_dir() and (path / "manifest.json").is_file()), reverse=True))

    def browse_project(self, widget):
        folder = remembered_directory(self,"project_open", "Select PichAnalysis project")
        if folder: widget.setText(folder)

    def load_source_runs(self, widget, combo):
        if not self.project: return
        try:
            from ..core.experiment_comparison import source_project
            source = source_project(self.project, widget.text().strip() or None)
            combo.clear(); combo.addItems(list_runs(source))
        except Exception as error:
            QMessageBox.warning(self, "GSEA source", str(error))

    def compare(self):
        if not self.project: return
        try:
            root = compare_runs(self.project, self.source_a.text().strip() or None,
                self.compare_run_a.currentText(), self.source_b.text().strip() or None,
                self.compare_run_b.currentText(),
                biological_correspondence_confirmed=self.confirm_biology.isChecked(),
                contrast_orientation_confirmed=self.confirm_orientation.isChecked(),
                reverse_b=self.reverse_b.isChecked())
            import pandas as pd
            self.comparison_root = root
            self.comparison_history.insertItem(0, root.name)
            self.comparison_history.setCurrentIndex(0)
            self.fill(self.compare_table, pd.read_csv(root / "comparison.csv", dtype=str, keep_default_na=False))
            self.compare_note.setText(f"Comparison stored in the current project: {root}")
        except Exception as error:
            QMessageBox.warning(self, "GSEA comparison", str(error))

    def show_comparison(self, comparison_id):
        if not self.project or not comparison_id: return
        try:
            import json
            import pandas as pd
            root = Path(self.project.root) / "analyses/GSEA/comparisons" / comparison_id
            manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
            for name, expected in manifest["artifact_hashes"].items():
                from ..core.gsea_analysis import sha256
                if sha256(root / name) != expected:
                    raise ValueError(f"Frozen comparison artifact changed: {name}")
            self.comparison_root = root
            self.fill(self.compare_table, pd.read_csv(root / "comparison.csv", dtype=str, keep_default_na=False))
            self.compare_note.setText(f"Frozen comparison stored in the current project: {root}")
        except Exception as error:
            self.comparison_root = None
            QMessageBox.warning(self, "GSEA comparison history", str(error))

    def export_comparison_plot(self):
        if not self.comparison_root: return
        folder = remembered_directory(self,"graph_export", "Export NES comparison")
        if not folder: return
        try:
            plot_comparison(self.comparison_root, self.runtime, Path(folder) / "nes_comparison")
            QMessageBox.information(self, "GSEA comparison", f"NES plot exported to {folder}.")
        except Exception as error:
            QMessageBox.warning(self, "GSEA comparison", str(error))

    def parameters(self):
        return GSEAParameters(
            self.run_choice.currentText(), ("method_t", "log2fc", "signed_log10_p")[self.metric.currentIndex()],
            ("unique", "maximum_absolute", "median")[self.strategy.currentIndex()],
            tuple(name for name, box in self.collections.items() if box.isChecked()),
            self.minimum.value(), self.maximum.value(), self.fdr.value(), self.weight.value(), self.seed.value(),
            tuple(value.strip().upper() for value in self.go_evidence.text().split(",") if value.strip()))

    @staticmethod
    def fill(table, frame):
        table.setSortingEnabled(False); table.clear()
        table.setRowCount(len(frame)); table.setColumnCount(len(frame.columns))
        table.setHorizontalHeaderLabels(list(frame.columns))
        for i, row in enumerate(frame.itertuples(index=False, name=None)):
            for j, value in enumerate(row):
                table.setItem(i, j, QTableWidgetItem(str(value)))
        table.setSortingEnabled(True)

    def preview(self):
        if not self.project: return
        try:
            result = prepare(self.project, self.manager, self.parameters())
            summary = result["summary"]
            metadata = result["differential"]["metadata"]
            prefix = (f"Experiment: {metadata.get('experiment')}; dataset: {metadata.get('dataset_name')}; "
                f"method: {metadata.get('statistical_method')}; contrast: "
                f"{metadata.get('condition_A')} - {metadata.get('condition_B')}. ")
            details = (
                "Eligible entities: {initially_eligible_entities}; mapped genes: {mapped_genes}; "
                "genes with multiple entities: {genes_with_multiple_entities}; excluded entities: {excluded_entities}; "
                "multiple-entity genes with opposing signs: {multiple_entity_genes_with_opposite_signs}; "
                "final ranked genes: {final_ranked_genes}; ties: {rank_ties}; zero statistics: {zero_statistics}. "
                "BH correction is within each collection.").format(**summary)
            self.summary.setText(prefix + details)
            self.fill(self.preview_table, result["ranking"].head(100))
            self.fill(self.excluded_table, result["excluded"].head(100))
        except Exception as error:
            QMessageBox.warning(self, "GSEA preview", str(error))

    def execute(self):
        if not self.project or self.worker: return
        try: prepare(self.project, self.manager, self.parameters())
        except Exception as error:
            QMessageBox.warning(self, "GSEA configuration", str(error)); return
        self.run_button.setEnabled(False)
        self.worker = GSEAWorker(self.project, self.manager, self.runtime, self.parameters())
        self.worker.succeeded.connect(self._finished)
        self.worker.failed.connect(self._failed)
        self.worker.finished.connect(self._worker_done)
        self.worker.start()

    def _worker_done(self):
        self.worker = None

    def _finished(self, output):
        self.run_button.setEnabled(True)
        self.history.insertItem(0, output["metadata"]["run_id"])
        self.history.setCurrentIndex(0); self.tabs.setCurrentIndex(1)

    def _failed(self, message):
        self.run_button.setEnabled(True)
        QMessageBox.critical(self, "GSEA failed", message)

    def show_run(self, run_id):
        if not self.project or not run_id: return
        try:
            self.current = load_run(self.project, run_id)
            self.fill(self.result_table, self.current["tables"]["results"])
            self.filter_results(self.search.text())
        except Exception as error:
            self.current = None
            QMessageBox.warning(self, "GSEA history", str(error))

    def filter_results(self, query):
        query = query.strip().casefold()
        for row in range(self.result_table.rowCount()):
            values = " ".join(self.result_table.item(row, column).text()
                              for column in range(self.result_table.columnCount())
                              if self.result_table.item(row, column))
            self.result_table.setRowHidden(row, bool(query and query not in values.casefold()))

    def show_selected_members(self):
        if not self.current or self.result_table.currentRow() < 0: return
        row = self.result_table.currentRow()
        headers = [self.result_table.horizontalHeaderItem(i).text()
                   for i in range(self.result_table.columnCount())]
        if "collection" not in headers or "set_id" not in headers: return
        collection = self.result_table.item(row, headers.index("collection")).text()
        set_id = self.result_table.item(row, headers.index("set_id")).text()
        sets = self.current["tables"]["gene_sets"]
        members = sorted(set(sets.loc[(sets.collection == collection) & (sets.set_id == set_id), "gene_id"]))
        results = self.current["tables"]["results"]
        selected = results[(results.collection == collection) & (results.set_id == set_id)]
        leading = selected.iloc[0].leading_edge_genes if len(selected) else ""
        leading_members={item.strip() for item in str(leading).replace(";",",").split(",") if item.strip()}
        member_frame=pd.DataFrame({"ncbi_gene_id":members,"membership_role":["leading_edge" if item in leading_members else "documented_set_member" for item in members],
                                   "collection":collection,"set_id":set_id})
        self.fill(self.member_table,member_frame)
        self.members.setText(f"Members ({len(members)}): {', '.join(members)}. "
                             f"Leading edge: {leading or 'None'}.")

    def export_results(self):
        if not self.current: return
        name = self.export_choice.currentText()
        filename, _ = remembered_save(self,"table_export", "Export GSEA table", f"gsea_{name}.csv", "CSV (*.csv)")
        if filename:
            import shutil
            shutil.copy2(self.current["root"] / f"{name}.csv", Path(filename))

    def export_comparison(self):
        if not self.comparison_root: return
        filename, _ = remembered_save(self,"table_export", "Export GSEA comparison", "gsea_comparison.csv", "CSV (*.csv)")
        if filename:
            import shutil
            shutil.copy2(self.comparison_root / "comparison.csv", Path(filename))

    def plot_selected(self):
        if not self.current or self.result_table.currentRow() < 0: return
        row = self.result_table.currentRow()
        headers = [self.result_table.horizontalHeaderItem(i).text()
                   for i in range(self.result_table.columnCount())]
        collection = self.result_table.item(row, headers.index("collection")).text()
        set_id = self.result_table.item(row, headers.index("set_id")).text()
        folder = remembered_directory(self,"graph_export", "Export enrichment curve")
        if not folder: return
        try:
            plot_enrichment(self.project, self.current["metadata"]["run_id"], collection,
                            set_id, self.runtime, Path(folder) / "enrichment_curve")
            QMessageBox.information(self, "GSEA plot", f"Enrichment curve exported to {folder}.")
        except Exception as error:
            QMessageBox.warning(self, "GSEA plot", str(error))

    def handoff_selected(self):
        if not self.current or self.result_table.currentRow() < 0: return
        row = self.result_table.currentRow()
        headers = [self.result_table.horizontalHeaderItem(i).text()
                   for i in range(self.result_table.columnCount())]
        collection = self.result_table.item(row, headers.index("collection")).text()
        set_id = self.result_table.item(row, headers.index("set_id")).text()
        try:
            handoff = leading_edge_handoff(self.project, self.current["metadata"]["run_id"],
                                           collection, set_id, self.destination.currentText())
            self.derived_target_requested.emit(handoff)
        except Exception as error:
            QMessageBox.warning(self, "Leading-edge handoff", str(error))

    def export_plots(self):
        if not self.current: return
        folder = remembered_directory(self,"graph_export", "Export GSEA summary plots")
        if not folder: return
        try:
            plot_summary(self.project, self.current["metadata"]["run_id"], self.runtime, Path(folder))
            QMessageBox.information(self, "GSEA plots", f"NES bar and dot plots exported to {folder}.")
        except Exception as error:
            QMessageBox.warning(self, "GSEA plots", str(error))
