import os
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QListWidgetItem, QMainWindow, QPushButton, QToolButton, QVBoxLayout, QWidget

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
    first.recent.cellWidget(0, 6).findChildren(QToolButton)[0].click()
    other = tmp_path / "other"
    other.mkdir()
    second_project = SimpleNamespace(root=other,name="Control",config={})
    first.remember_project(second_project)
    second = page()
    assert [second.recent.item(0,col).text() for col in range(3)] == ["★", "Study", "Sample A"]
    second.show_project(second_project)
    assert second.recent.item(1,5).text()=="Active"
    second.recent.selectRow(1)
    actions=[]
    second.project_action_requested.connect(lambda operation,path: actions.append((operation,path)))
    second.recent.cellWidget(0,6).findChildren(QToolButton)[1].click()
    assert actions==[("copy",str(before))]
    opened=[]
    second.recent_open_requested.connect(opened.append)
    second.resize(1050,560);second.show();app.processEvents()
    point=second.recent.visualItemRect(second.recent.item(0,1)).center()
    QTest.mouseClick(second.recent.viewport(),Qt.MouseButton.LeftButton,pos=point)
    QTest.mouseDClick(second.recent.viewport(),Qt.MouseButton.LeftButton,pos=point)
    assert opened==[str(before)]

    after = tmp_path / "after"
    before.rename(after)
    second._refresh_recent()
    assert second.recent.item(0,5).text()=="Location unavailable"
    project.root = after
    accessed = second._records()[str(before)]["accessed"]
    second.remember_project(project, before, accessed=False)
    record = second._records()[str(after)]
    assert second.recent.rowCount() == 2 and record["pinned"] and record["accessed"] == accessed
    second.recent.cellWidget(0,6).findChildren(QToolButton)[3].click()
    assert page().recent.rowCount() == 1 and after.is_dir()
    second.close()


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
