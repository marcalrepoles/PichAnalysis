"""Browse and manage default, project custom, and historical R scripts."""
from __future__ import annotations
from .compact_controls import ActionBar
from .dialog_folders import remembered_file

import shutil
from pathlib import Path

from PySide6.QtCore import QTimer, Signal
from PySide6.QtWidgets import (QComboBox, QFileDialog, QHBoxLayout, QInputDialog,
    QLabel, QMessageBox, QPlainTextEdit, QPushButton, QVBoxLayout, QWidget)

from ..core.r_runtime import RRuntime
from ..core.script_versions import (ScriptVersionError, compare_default, create_custom,
    delete_custom, import_custom, relative_name, save_custom, source_paths, validate_syntax)


class ScriptsPage(QWidget):
    test_requested = Signal()
    selection_changed = Signal(str)

    def __init__(self, scripts_dir: Path, runtime: RRuntime) -> None:
        super().__init__()
        self.scripts_dir = Path(scripts_dir)
        self.project_scripts_dir: Path | None = None
        self.runtime = runtime
        self.runtime_status = QLabel()
        self.test_button = QPushButton("Test R")
        self.category = QComboBox(); self.category.addItems(["Default", "Custom", "Snapshot"])
        self.script_picker = QComboBox()
        self.selection_status = QLabel()
        self.script_view = QPlainTextEdit(); self.script_view.setReadOnly(True)
        self.result_view = QPlainTextEdit(); self.result_view.setReadOnly(True)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("R Runtime")); layout.addWidget(self.runtime_status)
        layout.addWidget(self.test_button); layout.addWidget(QLabel("Application R scripts"))
        choice = QHBoxLayout(); choice.addWidget(self.category); choice.addWidget(self.script_picker)
        layout.addLayout(choice); layout.addWidget(self.selection_status)
        layout.addWidget(self.script_view, 2)
        actions = (("Create custom version", self.create_custom), ("Edit", self.edit),
            ("Save", self.save), ("Import", self.import_script), ("Export", self.export_script),
            ("Compare with default", self.compare), ("Restore default", self.restore),
            ("Delete custom version", self.delete), ("Validate syntax", self.validate),
            ("Use custom for next analysis", self.arm_custom),
            ("Use default for next analysis", self.use_default))
        self.buttons = {}
        for group in (actions[:5], actions[5:9], actions[9:]):
            row = ActionBar()
            for name, callback in group:
                button = QPushButton(name); button.clicked.connect(callback)
                self.buttons[name] = button; row.addWidget(button)
            layout.addLayout(row)
        layout.addWidget(QLabel("Result / Session logs")); layout.addWidget(self.result_view, 1)
        self.test_button.clicked.connect(self.test_requested)
        self.category.currentTextChanged.connect(self.refresh_scripts)
        self.script_picker.currentIndexChanged.connect(self._show_script)
        self.selection_timer = QTimer(self)
        self.selection_timer.timeout.connect(self._update_selection_status)
        self.selection_timer.start(500)
        self.refresh_runtime(runtime); self.refresh_scripts()

    @property
    def project_root(self) -> Path | None:
        return self.project_scripts_dir.parent.parent if self.project_scripts_dir else None

    def refresh_runtime(self, runtime: RRuntime) -> None:
        if runtime.available:
            self.runtime_status.setText(f"Found\nExecutable: {runtime.executable}\nVersion: {runtime.version() or 'unknown'}")
        else:
            self.runtime_status.setText("Not found. Scientific analyses require R and Rscript on PATH.")
        self.test_button.setEnabled(runtime.available)

    def refresh_scripts(self) -> None:
        previous = self.script_picker.currentData()
        self.script_picker.clear()
        category = self.category.currentText()
        for _, path in source_paths(self.scripts_dir, self.project_root)[category]:
            if category == "Default": label = path.relative_to(self.scripts_dir).as_posix()
            elif category == "Custom": label = path.relative_to(self.project_root / "scripts/custom").as_posix()
            else: label = path.relative_to(self.project_root / "scripts").as_posix()
            self.script_picker.addItem(label, str(path))
        if previous:
            index = self.script_picker.findData(previous)
            if index >= 0: self.script_picker.setCurrentIndex(index)
        self._show_script()
        self._update_selection_status()

    def _update_selection_status(self) -> None:
        text = (f"Next scientific analysis: {self.runtime.next_script_selection} scripts. "
            "Custom selection applies once and is not scientifically validated by default.")
        if self.selection_status.text() != text:
            self.selection_status.setText(text)
            self.selection_changed.emit(text)

    def set_project_scripts(self, directory: Path | None) -> None:
        self.project_scripts_dir = Path(directory) if directory else None
        self.refresh_scripts()

    def _current(self) -> tuple[str, Path, str] | None:
        path = self.script_picker.currentData()
        if not path: return None
        category = self.category.currentText()
        root = self.scripts_dir if category == "Default" else (
            self.project_root / "scripts/custom" if category == "Custom" else self.project_root / "scripts")
        return category, Path(path), Path(path).relative_to(root).as_posix()

    def _show_script(self, *_args) -> None:
        selected = self._current(); self.script_view.setReadOnly(True)
        if not selected: self.script_view.clear(); return
        try: self.script_view.setPlainText(selected[1].read_text(encoding="utf-8"))
        except OSError as error: self.script_view.setPlainText(f"Could not open the script: {error}")

    def _error(self, error: Exception) -> None:
        QMessageBox.warning(self, "R scripts", str(error))

    def create_custom(self) -> None:
        if not self.project_root: return self._error(ScriptVersionError("Open a project first."))
        selected = self._current()
        if not selected or selected[0] != "Default":
            return self._error(ScriptVersionError("Select a Default script to create a custom version."))
        try:
            create_custom(self.scripts_dir, self.project_root, selected[2])
            self.category.setCurrentText("Custom"); self.refresh_scripts()
            self.script_picker.setCurrentIndex(self.script_picker.findText(selected[2]))
        except (OSError, ScriptVersionError) as error: self._error(error)

    def edit(self) -> None:
        selected = self._current()
        if not selected or selected[0] != "Custom":
            return self._error(ScriptVersionError("Only Custom scripts can be edited."))
        self.script_view.setReadOnly(False)

    def save(self) -> None:
        selected = self._current()
        if not selected or selected[0] != "Custom" or self.script_view.isReadOnly():
            return self._error(ScriptVersionError("Select Edit on a Custom script first."))
        try:
            save_custom(self.project_root, selected[2], self.script_view.toPlainText())
            self.script_view.setReadOnly(True)
        except (OSError, ScriptVersionError) as error: self._error(error)

    def import_script(self) -> None:
        if not self.project_root: return self._error(ScriptVersionError("Open a project first."))
        filename, _ = remembered_file(self, "script_import", "Import R script", "", "R scripts (*.R *.r)")
        if not filename: return
        name, accepted = QInputDialog.getText(self, "Custom script path",
            "Relative path in project (for example 03_go_analysis.R or lib/common.R):", text=Path(filename).name)
        if not accepted: return
        try:
            relative_name(name); import_custom(self.project_root, name, Path(filename))
            self.category.setCurrentText("Custom"); self.refresh_scripts()
            self.script_picker.setCurrentIndex(self.script_picker.findText(name))
        except (OSError, ScriptVersionError) as error: self._error(error)

    def export_script(self) -> None:
        selected = self._current()
        if not selected: return
        filename, _ = remembered_file(self, "script_export", "Export R script", selected[1].name, "R scripts (*.R)", save=True)
        if filename:
            try: shutil.copy2(selected[1], filename)
            except OSError as error: self._error(error)

    def compare(self) -> None:
        selected = self._current()
        if not selected or selected[0] != "Custom":
            return self._error(ScriptVersionError("Select a Custom script to compare with Default."))
        try:
            diff = compare_default(self.scripts_dir, self.project_root, selected[2])
            self.result_view.setPlainText(diff or "No differences from Default.")
        except (OSError, ScriptVersionError) as error: self._error(error)

    def restore(self) -> None:
        selected = self._current()
        if not selected or selected[0] != "Custom":
            return self._error(ScriptVersionError("Select a Custom script to restore."))
        default = self.scripts_dir / selected[2]
        if not default.is_file(): return self._error(ScriptVersionError("No Default version exists."))
        if QMessageBox.question(self, "Restore default", "Replace this Custom script with its Default content?") != QMessageBox.StandardButton.Yes:
            return
        try:
            save_custom(self.project_root, selected[2], default.read_text(encoding="utf-8")); self._show_script()
        except (OSError, ScriptVersionError) as error: self._error(error)

    def delete(self) -> None:
        selected = self._current()
        if not selected or selected[0] != "Custom":
            return self._error(ScriptVersionError("Only Custom scripts can be deleted."))
        if QMessageBox.question(self, "Delete custom version", "Delete this Custom version? Historical snapshots remain available.") != QMessageBox.StandardButton.Yes:
            return
        try: delete_custom(self.project_root, selected[2]); self.refresh_scripts()
        except (OSError, ScriptVersionError) as error: self._error(error)

    def validate(self) -> None:
        selected = self._current()
        if not selected: return
        try:
            validate_syntax(self.runtime.executable, selected[1])
            self.result_view.setPlainText("R syntax is valid (parse only). Scientific validity has not been established.")
        except (OSError, ScriptVersionError) as error: self._error(error)

    def arm_custom(self) -> None:
        if not self.project_root: return self._error(ScriptVersionError("Open a project first."))
        if QMessageBox.question(self, "Use Custom scripts", "Use this project's Custom R scripts for the next scientific analysis? Custom results are not scientifically validated by default.") != QMessageBox.StandardButton.Yes:
            return
        try: self.runtime.arm_custom_once(); self.refresh_scripts()
        except ScriptVersionError as error: self._error(error)

    def use_default(self) -> None:
        self.runtime.cancel_custom_selection(); self.refresh_scripts()
