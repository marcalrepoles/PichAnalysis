from __future__ import annotations

from PySide6.QtWidgets import QLabel, QPushButton, QVBoxLayout, QWidget

from ..core.project import Project


class ProjectPage(QWidget):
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
        layout.addWidget(self.new_button)
        layout.addWidget(self.open_button)
        for button in (self.folder_button,self.close_button,self.rename_button,self.copy_button,self.move_button,self.backup_button,self.restore_button,self.audit_button):layout.addWidget(button)
        layout.addWidget(self.details)
        layout.addStretch()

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
