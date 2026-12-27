from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtWidgets import (
    QFormLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit, QMenu, QPushButton,
    QSizePolicy, QStyle, QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout, QWidget,
)

from ..core.project import Project
from .compact_controls import ActionBar


class ProjectPage(QWidget):
    recent_open_requested = Signal(str)
    recent_relocate_requested = Signal(str)
    project_action_requested = Signal(str, str)
    recent_widths = (52, 132, 112, 124, 125, 83, 150)

    def __init__(self) -> None:
        super().__init__()
        self.settings = QSettings("PichAnalysis", "PichAnalysis")
        self.active_path = None
        self.new_button = QPushButton("New Project")
        self.open_button = QPushButton("Open Existing Project")
        self.restore_button = QPushButton("Restore Backup")
        layout = QVBoxLayout(self)
        primary = ActionBar()
        for button in (self.new_button, self.open_button, self.restore_button):
            primary.addWidget(button)
        layout.addLayout(primary)

        active = QGroupBox("Active Project")
        self.active_fields = {}
        form = QFormLayout(active)
        for name in ("Project name", "Experiment", "Dataset", "Project location", "Imported file"):
            field = QLabel()
            field.setTextFormat(Qt.TextFormat.PlainText)
            field.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            field.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
            self.active_fields[name] = field
            form.addRow(name, field)
        self.active_form = form
        self.no_active = QLabel("No project is open.")
        form.addRow(self.no_active)
        self.active_actions = QWidget()
        form.addRow(self.active_actions)
        layout.addWidget(active)

        layout.addWidget(QLabel("Recent Projects"))
        self.search = QLineEdit(placeholderText="Search by project, dataset or location")
        self.search.setClearButtonEnabled(True)
        layout.addWidget(self.search)
        self.recent = QTableWidget(0, 7)
        self.recent.setProperty("preserveTableLayout", True)
        self.recent.setHorizontalHeaderLabels(("Pinned", "Project", "Dataset", "Location",
                                               "Last accessed", "Status", "Actions"))
        self.recent.verticalHeader().hide()
        self.recent.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.recent.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.recent.setAlternatingRowColors(True)
        for i, width in enumerate(self.recent_widths):
            self.recent.setColumnWidth(i, width)
        self._resizing_columns = False
        self._manual_columns = False
        self.recent.horizontalHeader().sectionResized.connect(self._remember_column_resize)
        layout.addWidget(self.recent, 1)
        self.recent.cellDoubleClicked.connect(
            lambda row, column: self.recent_open_requested.emit(
                self.recent.item(row, 1).data(Qt.ItemDataRole.UserRole))
        )
        self.search.textChanged.connect(self._refresh_recent)
        self.clear_project()

    def _remember_column_resize(self, *_):
        if not self._resizing_columns:
            self._manual_columns = True

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not hasattr(self, "recent") or self._manual_columns:
            return
        widths = list(self.recent_widths)
        spare = max(0, self.recent.viewport().width() - sum(widths))
        widths[1] += spare * 3 // 5
        widths[2] += spare - spare * 3 // 5
        self._resizing_columns = True
        for index, width in enumerate(widths):
            self.recent.setColumnWidth(index, width)
        self._resizing_columns = False

    def _icon_action(self, label, icon=None, text=""):
        button = QToolButton()
        button.setToolTip(label)
        button.setAccessibleName(label)
        if icon is not None:
            button.setIcon(self.style().standardIcon(icon))
        button.setText(text)
        return button

    def _add_actions(self, layout, path, present, pinned, *, recent=True):
        active = path == self.active_path
        style = QStyle.StandardPixmap

        def action(operation, label, icon, enabled=True):
            button = self._icon_action(label, icon)
            button.setEnabled(enabled)
            button.clicked.connect(lambda: self.project_action_requested.emit(operation, path))
            layout.addWidget(button)

        if recent:
            pin = self._icon_action("Unpin project" if pinned else "Pin project", text="📌")
            pin.setCheckable(True)
            pin.setChecked(pinned)
            pin.clicked.connect(lambda: self._toggle_pin(path))
            layout.addWidget(pin)
        action("copy", "Copy Project", style.SP_FileIcon, present)
        action("folder", "Open Project Folder", style.SP_DirOpenIcon, present)
        if recent:
            remove = self._icon_action("Remove from Recent Projects (keeps files)", style.SP_TrashIcon)
            remove.clicked.connect(lambda: self._forget(path))
            layout.addWidget(remove)
        more = self._icon_action("More Actions", text="⋯")
        menu = QMenu(more)
        for operation, label, allowed in (("rename", "Rename Project", active and present),
                                          ("move", "Move Project", active and present),
                                          ("backup", "Create Backup", present),
                                          ("audit", "Check Project Integrity", present)):
            if present and not active and operation in {"rename", "move"}:
                label += " (open project first)"
            item = menu.addAction(label)
            item.setEnabled(allowed)
            item.triggered.connect(lambda checked=False, op=operation: self.project_action_requested.emit(op, path))
        if active:
            menu.addAction("Close Project", lambda: self.project_action_requested.emit("close", path))
        if not present and recent:
            menu.addAction("Locate Moved Project…", lambda: self.recent_relocate_requested.emit(path))
        more.setMenu(menu)
        more.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        layout.addWidget(more)
        layout.addStretch()

    def _records(self):
        try:
            data = json.loads(self.settings.value("recent_projects", "{}", type=str))
            return {p: row for p, row in data.items() if isinstance(row, dict)} if isinstance(data, dict) else {}
        except (TypeError, ValueError):
            return {}

    def _save_records(self, records):
        self.settings.setValue("recent_projects", json.dumps(records))
        self._refresh_recent()

    @staticmethod
    def _access_time(record):
        try:
            return datetime.fromisoformat(str(record.get("accessed", ""))).timestamp()
        except (ValueError, OverflowError, OSError):
            return float("-inf")

    def _refresh_recent(self):
        query = self.search.text().casefold().strip()
        records = self._records()
        ordered = sorted(records.items(), key=lambda pair: (
            bool(pair[1].get("pinned")), self._access_time(pair[1])), reverse=True)
        self.recent.setRowCount(0)
        for path, record in ordered:
            name, dataset = (str(record.get(key) or "") for key in ("name", "dataset"))
            if query and not any(query in value.casefold() for value in (path, name, dataset)):
                continue
            present = Path(path).is_dir()
            pinned = bool(record.get("pinned"))
            status = "Active" if path == self.active_path else "" if present else "Location unavailable"
            stamp = str(record.get("accessed") or "")
            row = self.recent.rowCount()
            self.recent.insertRow(row)
            for col, value in enumerate(("★" if pinned else "", name, dataset, path,
                                         stamp.replace("T", " ")[:16], status)):
                item = QTableWidgetItem(value)
                item.setToolTip(stamp if col == 4 else value)
                item.setData(Qt.ItemDataRole.UserRole, path)
                self.recent.setItem(row, col, item)
            buttons = QWidget()
            actions = QHBoxLayout(buttons)
            actions.setContentsMargins(2, 0, 2, 0)
            actions.setSpacing(2)
            self._add_actions(actions, path, present, pinned)
            self.recent.setCellWidget(row, 6, buttons)
            self.recent.setRowHeight(row, max(self.recent.verticalHeader().defaultSectionSize(), buttons.sizeHint().height()))
        old = self.active_actions.layout()
        if old is not None:
            while old.count():
                item = old.takeAt(0)
                if item.widget() is not None:
                    item.widget().deleteLater()
        elif self.active_path:
            old = QHBoxLayout(self.active_actions)
            old.setContentsMargins(0, 0, 0, 0)
        fallback = self.active_path is not None and self.active_path not in records
        self.active_actions.setVisible(fallback)
        if fallback:
            self._add_actions(old, self.active_path, Path(self.active_path).is_dir(), False, recent=False)

    def _toggle_pin(self, path):
        records = self._records()
        if path in records:
            records[path]["pinned"] = not records[path].get("pinned", False)
            self._save_records(records)

    def _forget(self, path):
        records = self._records()
        if path in records:
            del records[path]
            self._save_records(records)

    def remember_project(self, project, previous=None, *, accessed=True):
        records = self._records()
        path = str(project.root)
        old = records.pop(str(previous), {}) if previous else records.get(path, {})
        inputs = project.config.get("input", {})
        records[path] = {
            "name": project.name,
            "dataset": inputs.get("dataset_name") or inputs.get("processed_file") or "",
            "accessed": datetime.now().astimezone().isoformat(timespec="microseconds") if accessed else old.get("accessed", ""),
            "pinned": old.get("pinned", False),
        }
        self._save_records(records)

    def show_project(self, project: Project) -> None:
        self.active_path = str(project.root)
        inputs = project.config.get("input", {})
        values = (project.name, project.config.get("experiment", {}).get("name"),
                  inputs.get("dataset_name") or inputs.get("processed_file"),
                  self.active_path, inputs.get("original_file"))
        for field, value in zip(self.active_fields.values(), values):
            field.setText(str(value or "Not available"))
            field.setToolTip(str(value or ""))
            self.active_form.setRowVisible(field, True)
        self.no_active.hide()
        self._refresh_recent()

    def clear_project(self):
        self.active_path = None
        for field in self.active_fields.values():
            self.active_form.setRowVisible(field, False)
        self.no_active.show()
        self._refresh_recent()
