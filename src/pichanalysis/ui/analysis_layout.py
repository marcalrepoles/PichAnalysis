"""Shared compact layout for analysis configuration tabs."""
from html import escape

from PySide6.QtCore import Qt, QUrl, Signal
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QScrollArea, QVBoxLayout, QWidget
from ..core.resources import analysis_graphs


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
    layout = QVBoxLayout(page)
    layout.setContentsMargins(0, 0, 0, 0)
    scroll = QScrollArea(page)
    scroll.setWidgetResizable(True)
    scroll.setFrameShape(QScrollArea.Shape.NoFrame)
    scroll.setWidget(content)
    layout.addWidget(scroll, 1)
    layout.addWidget(run_button, 0, Qt.AlignmentFlag.AlignLeft)
    return page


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
