import os
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings, Qt
from PySide6.QtWidgets import QApplication, QListWidgetItem, QMainWindow, QPushButton, QVBoxLayout, QWidget

from pichanalysis import app as application_module
from pichanalysis.ui.analysis_layout import scrollable_configuration
from pichanalysis.ui.protein_selection import ProteinSelection
from pichanalysis.ui.project_page import ProjectPage


def test_recent_project_persists_pin_and_relocation(tmp_path):
    app = QApplication.instance() or QApplication([])
    settings_path = str(tmp_path / "preferences.ini")

    def page():
        widget = ProjectPage()
        widget.settings = QSettings(settings_path, QSettings.Format.IniFormat)
        widget._refresh_recent()
        return widget

    before = tmp_path / "before"
    before.mkdir()
    project = SimpleNamespace(root=before, name="Study", config={"input": {"dataset_name": "Sample A"}})
    first = page()
    first.remember_project(project)
    first.recent.setCurrentRow(0)
    first._toggle_pin()
    second = page()
    assert "★ Study | Sample A" in second.recent.item(0).text()

    after = tmp_path / "after"
    before.rename(after)
    second._refresh_recent()
    assert "Location unavailable" in second.recent.item(0).text()
    project.root = after
    second.remember_project(project, before)
    assert second.recent.count() == 1 and second._records()[str(after)]["pinned"]
    second.recent.setCurrentRow(0)
    second._forget_selected()
    assert page().recent.count() == 0 and after.is_dir()


def test_protein_search_preserves_selection_identity_and_fixed_run_action():
    app = QApplication.instance() or QApplication([])
    selector = ProteinSelection()
    for accession, row in (("P12345", 3), ("P12345-2", 7)):
        item = QListWidgetItem(f"GENE | {accession} | Example protein")
        item.setData(Qt.ItemDataRole.UserRole, row)
        selector.addItem(item)
        item.setSelected(True)
    selector.search.setText("p12345-2")
    assert selector.items.item(0).isHidden()
    assert [item.data(Qt.ItemDataRole.UserRole) for item in selector.selectedItems()] == [3, 7]
    config = QWidget()
    layout = QVBoxLayout(config)
    layout.addWidget(selector)
    run = QPushButton("Run analysis")
    layout.addWidget(run)
    wrapped = scrollable_configuration(config, run)
    assert run.parentWidget() == wrapped and layout.indexOf(run) == -1


def test_appearance_selection_is_restored(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    settings_path = str(tmp_path / "appearance.ini")
    settings = QSettings(settings_path, QSettings.Format.IniFormat)
    monkeypatch.setattr(application_module,"QSettings",lambda *_:settings)
    first = QMainWindow()
    application_module._configure_appearance(app,first)
    actions = {action.text():action for action in first.menuBar().actions()[0].menu().actions()}
    assert actions["System"].isChecked()
    try:
        actions["Dark"].trigger()
        second = QMainWindow()
        application_module._configure_appearance(app,second)
        choices = {action.text():action for action in second.menuBar().actions()[0].menu().actions()}
        assert settings.value("appearance")=="Dark" and choices["Dark"].isChecked()
    finally:
        actions["System"].trigger()
