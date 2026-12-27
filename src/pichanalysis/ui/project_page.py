from __future__ import annotations
from .compact_controls import ActionBar

import json
from datetime import datetime
from pathlib import Path

from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtWidgets import QGridLayout, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QPushButton, QVBoxLayout, QWidget

from ..core.project import Project


class ProjectPage(QWidget):
    recent_open_requested = Signal(str)
    recent_relocate_requested = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.new_button = QPushButton("New project")
        self.open_button = QPushButton("Open existing project")
        self.folder_button = QPushButton("Open project folder")
        self.close_button=QPushButton("Close project");self.rename_button=QPushButton("Rename project");self.copy_button=QPushButton("Copy project");self.move_button=QPushButton("Move project");self.backup_button=QPushButton("Create backup");self.restore_button=QPushButton("Restore backup");self.audit_button=QPushButton("Check project integrity")
        for button in (self.close_button,self.rename_button,self.copy_button,self.move_button,self.backup_button,self.audit_button):button.setEnabled(False)
        self.folder_button.setEnabled(False)
        self.details = QLabel("No project is open.")
        self.details.setWordWrap(True)
        layout = QVBoxLayout(self)
        primary = QHBoxLayout()
        primary.addWidget(self.new_button)
        primary.addWidget(self.open_button)
        primary.addStretch()
        layout.addLayout(primary)
        layout.addWidget(QLabel("Active project"))
        layout.addWidget(self.details)
        layout.addWidget(QLabel("Project management"))
        management = QGridLayout()
        buttons = (self.folder_button,self.rename_button,self.copy_button,self.move_button,
                   self.backup_button,self.restore_button,self.audit_button,self.close_button)
        for index, button in enumerate(buttons):
            management.addWidget(button, index // 2, index % 2, Qt.AlignmentFlag.AlignLeft)
        management.setColumnStretch(2, 1)
        layout.addLayout(management)
        layout.addWidget(QLabel("Recent projects"))
        self.recent = QListWidget()
        layout.addWidget(self.recent, 1)
        actions = ActionBar()
        for label, handler in (
            ("Pin / unpin", self._toggle_pin),
            ("Remove from list", self._forget_selected),
            ("Locate moved project", self._locate_selected),
        ):
            button = QPushButton(label)
            button.clicked.connect(handler)
            actions.addWidget(button)
        actions.addStretch()
        layout.addLayout(actions)
        self.recent.itemDoubleClicked.connect(
            lambda item: self.recent_open_requested.emit(item.data(Qt.ItemDataRole.UserRole))
        )
        self.settings = QSettings("PichAnalysis", "PichAnalysis")
        self._refresh_recent()

    def _records(self):
        try:
            data = json.loads(self.settings.value("recent_projects", "{}", type=str))
            if not isinstance(data, dict):
                return {}
            return {path: record for path, record in data.items()
                    if isinstance(record, dict) and all(key in record for key in ("name", "dataset", "accessed"))}
        except (TypeError, ValueError):
            return {}

    def _save_records(self, records):
        self.settings.setValue("recent_projects", json.dumps(records))
        self._refresh_recent()

    def _refresh_recent(self):
        self.recent.clear()
        ordered = sorted(self._records().items(), key=lambda pair: (
            pair[1].get("pinned", False), pair[1].get("accessed", "")
        ), reverse=True)
        for path, record in ordered:
            marker = "★ " if record.get("pinned") else ""
            status = "" if Path(path).is_dir() else " | Location unavailable"
            item = QListWidgetItem(
                f"{marker}{record['name']} | {record['dataset']} | {record['accessed']}{status}\n{path}"
            )
            item.setData(Qt.ItemDataRole.UserRole, path)
            self.recent.addItem(item)

    def _selected_path(self):
        item = self.recent.currentItem()
        return item.data(Qt.ItemDataRole.UserRole) if item else None

    def _toggle_pin(self):
        path, records = self._selected_path(), self._records()
        if path in records:
            records[path]["pinned"] = not records[path].get("pinned", False)
            self._save_records(records)

    def _forget_selected(self):
        path, records = self._selected_path(), self._records()
        if path in records:
            del records[path]
            self._save_records(records)

    def _locate_selected(self):
        path = self._selected_path()
        if path:
            self.recent_relocate_requested.emit(path)

    def remember_project(self, project, previous=None):
        records = self._records()
        path = str(project.root)
        old = records.pop(str(previous), {}) if previous else records.get(path, {})
        inputs = project.config.get("input", {})
        records[path] = {
            "name": project.name,
            "dataset": inputs.get("dataset_name") or inputs.get("processed_file") or "Unknown",
            "accessed": datetime.now().astimezone().isoformat(timespec="minutes"),
            "pinned": old.get("pinned", False),
        }
        self._save_records(records)

    def show_project(self, project: Project) -> None:
        imported = project.config.get("input", {}).get("original_file") or "None"
        experiment=project.config.get("experiment",{}).get("name") or "Unknown"
        dataset=project.config.get("input",{}).get("dataset_name") or project.config.get("input",{}).get("processed_file") or "Unknown"
        self.details.setText(
            f"Active project: {project.name}\nExperiment: {experiment}\nDataset: {dataset}\nFolder: {project.root}\nImported file: {imported}"
        )
        self.folder_button.setEnabled(True)
        for button in (self.close_button,self.rename_button,self.copy_button,self.move_button,self.backup_button,self.audit_button):button.setEnabled(True)
    def clear_project(self):
        self.details.setText("No project is open.");self.folder_button.setEnabled(False)
        for button in (self.close_button,self.rename_button,self.copy_button,self.move_button,self.backup_button,self.audit_button):button.setEnabled(False)
