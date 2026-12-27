"""Shared compact layout for analysis configuration tabs."""
import csv
import json
from datetime import datetime
from html import escape

from PySide6.QtCore import Qt, QUrl, Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QScrollArea, QSizePolicy, QVBoxLayout, QWidget
from ..core.resources import analysis_graphs


IDENTICAL_ENRICHMENT_SETS = "Enrichment is not informative because the target and background are identical."


def add_history_run(combo, run_id, metadata_path, analysis, *, target_key, background_key, method_key):
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if not isinstance(metadata, dict):
            metadata = {}
    except (OSError, ValueError):
        metadata = {}
    timestamp = metadata.get("created_at") or metadata.get("started_at") or metadata.get("finished_at")
    if timestamp:
        date = str(timestamp).replace("T", " ")[:16]
    else:
        try:
            date = datetime.strptime(run_id, "%Y%m%dT%H%M%SZ").strftime("%Y-%m-%d %H:%M")
        except ValueError:
            date = "Unknown date"
    label = [date, analysis]
    if target := metadata.get(target_key):
        label.append(str(target))
    if background := metadata.get(background_key):
        label.append(f"Background: {background}")
    if method := metadata.get(method_key):
        label.append(str(method))
    combo.addItem(" | ".join(label), run_id)
    details = [f"Run ID: {run_id}"]
    if timestamp:
        details.append(f"Timestamp: {timestamp}")
    details += [f"{key}: {metadata[key]}" for key in
                (target_key, background_key, method_key, "snapshot_id", "snapshot_manifest_sha256")
                if key in metadata]
    combo.setItemData(combo.count()-1, "\n".join(details), Qt.ItemDataRole.ToolTipRole)


def frozen_enrichment_note(folder, column, *, suffix=""):
    """Require both resolved, run-scoped identity lists before reporting equality."""
    sets = []
    try:
        for name in ("target", "background"):
            with (folder / f"{name}{suffix}.csv").open(encoding="utf-8-sig", newline="") as file:
                rows = csv.DictReader(file)
                sets.append({row[column] for row in rows if row[column]})
    except (OSError, KeyError, UnicodeError, csv.Error):
        return ""
    return IDENTICAL_ENRICHMENT_SETS if sets[0] and sets[0] == sets[1] else ""


class DatabaseDescription(QLabel):
    updated = Signal(str)

    def setText(self, text):
        super().setText(text)
        self.updated.emit(text)


def compact_database_details(layout, details, manage, name):
    index = layout.indexOf(details)
    if index < 0:
        return
    container = QWidget()
    wrapper = QVBoxLayout(container)
    wrapper.setContentsMargins(0, 0, 0, 0)
    header = QHBoxLayout()
    summary = QLabel()
    summary.setWordWrap(True)
    toggle = QPushButton("Details")
    toggle.setCheckable(True)
    toggle.toggled.connect(details.setVisible)
    manage.setText("Manage database")
    header.addWidget(summary, 1)
    header.addWidget(toggle)
    header.addWidget(manage)
    wrapper.addLayout(header)
    wrapper.addWidget(details)
    details.hide()
    layout.insertWidget(index, container)

    def update(text):
        fields = [line.partition(":")[2].strip() or "Unknown" for line in text.splitlines()
                  if line.partition(":")[0].strip().casefold() in {
                      "status", "metadata status", "version", "release", "string version",
                      "reactome release", "interpro release", "pfam release", "organism",
                  }]
        summary.setText(" | ".join([name, *fields]))

    details.updated.connect(update)
    update(details.text())


def scrollable_configuration(content: QWidget, run_button: QWidget) -> QWidget:
    """Keep the run action visible while configuration controls scroll."""
    page = QWidget()
    page.setProperty("analysisConfiguration", True)
    layout = QVBoxLayout(page)
    layout.setContentsMargins(0, 0, 0, 0)
    scroll = QScrollArea(page)
    scroll.setWidgetResizable(True)
    scroll.setFrameShape(QScrollArea.Shape.NoFrame)
    content.layout().setAlignment(Qt.AlignmentFlag.AlignTop)
    content.layout().setSpacing(6)
    scroll.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
    scroll.setWidget(content)
    layout.addWidget(scroll, 1)
    layout.addWidget(run_button, 0, Qt.AlignmentFlag.AlignLeft)
    return page


def bind_result_actions(tabs, toolbar):
    """Keep configuration and history free of controls for result artifacts."""
    def update(index):
        page = tabs.widget(index)
        toolbar.setVisible(page is not None and not page.property("analysisConfiguration")
                           and not page.property("hideResultActions")
                           and tabs.tabText(index) != "History")

    tabs.currentChanged.connect(update)
    update(tabs.currentIndex())
    return update


def add_result_toolbar(layout, tabs, actions, *, table_action=None, graph_action=None):
    toolbar = QWidget()
    toolbar.setLayout(actions)
    layout.addWidget(toolbar)
    bind_result_actions(tabs, toolbar)
    def update_artifacts(index):
        graphs = tabs.tabText(index) in {"Graphs", "Plots"}
        if table_action is not None:
            table_action.setVisible(not graphs)
        if graph_action is not None:
            graph_action.setVisible(graphs)
    tabs.currentChanged.connect(update_artifacts)
    update_artifacts(tabs.currentIndex())


def collapse_form(group, form):
    def update(expanded):
        for row in range(form.rowCount()):
            form.setRowVisible(row, expanded)
    group.toggled.connect(update)
    update(group.isChecked())


def show_run_status(label, title, root, metadata):
    run = escape(str(metadata.get("run_id","Unknown")))
    body = f"Loaded {escape(title)} run: {run}"
    if metadata.get("completion_status") == "Partial":
        body += " | Partial (plot export failure)"
        log = analysis_graphs(root,metadata,historical=root.parent.name=="runs") / "plot_failures.csv"
        if log.is_file():
            url = escape(QUrl.fromLocalFile(str(log)).toString(),quote=True)
            body += f' | <a href="{url}">Open plot failure log</a>'
    note = metadata.get("enrichment_note")
    if isinstance(note,str) and note:
        body += "<br>" + escape(note)
    label.setOpenExternalLinks(True)
    label.setWordWrap(True)
    label.setTextFormat(Qt.TextFormat.RichText)
    label.setText(body)
