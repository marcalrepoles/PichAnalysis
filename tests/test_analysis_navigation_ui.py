import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication
import pandas as pd

from pichanalysis.core.database_manager import DatabaseManager
from pichanalysis.core.project import create_project
from pichanalysis.ui import analyses_page
from pichanalysis.ui.navigation_icons import SectionSidebar


def test_cards_open_the_existing_widgets_and_sidebar_can_collapse(tmp_path):
    app = QApplication.instance() or QApplication([])
    page = analyses_page.AnalysesPage(DatabaseManager(tmp_path / "db"))
    navigator = page.module_tabs
    page.resize(900, 640)
    page.show()
    app.processEvents()
    assert len(navigator.cards) == 17
    for name, card in navigator.cards.items():
        navigator.home_button.click()
        card.click()
        assert navigator.currentWidget() is navigator.destinations[name].page
        assert navigator.title.text() == name
    navigator.cards["Functional comparison"].click()
    experiment = page.experiment_comparison_page
    assert experiment.tabs.currentWidget() is experiment.functional
    sidebar = SectionSidebar((("Project", "folder-open"), ("Analyses", "layout-grid")))
    sidebar.navigation.setCurrentRow(1)
    expanded = sidebar.width()
    sidebar.toggle.click()
    assert sidebar.width() < expanded
    assert sidebar.navigation.currentRow() == 1
    assert sidebar.navigation.item(1).toolTip() == "Analyses"
    assert not sidebar.navigation.item(1).icon().isNull()
    sidebar.toggle.click()
    assert sidebar.navigation.item(1).text() == "Analyses"
    page.close()
    sidebar.close()
    app.processEvents()


def test_home_back_forward_preserve_loaded_view_and_internal_tab(tmp_path):
    app = QApplication.instance() or QApplication([])
    page = analyses_page.AnalysesPage(DatabaseManager(tmp_path / "db"))
    navigator = page.module_tabs
    navigator.cards["KEGG Pathways"].click()
    kegg = page.kegg_page
    kegg.tabs.setCurrentWidget(kegg.viewer)
    kegg.fdr.setValue(.12)
    result = object()
    kegg.outputs = result
    navigator.home_button.click()
    navigator.cards["Gene Ontology"].click()
    navigator.back_button.click()
    assert navigator.currentWidget() is navigator.home_page
    navigator.back_button.click()
    assert navigator.currentWidget() is kegg
    assert kegg.tabs.currentWidget() is kegg.viewer and kegg.fdr.value() == .12
    assert kegg.outputs is result
    navigator.forward_button.click()
    navigator.cards["Reactome"].click()
    assert not navigator.forward_button.isEnabled()
    assert navigator.currentWidget() is page.reactome_page
    page.close()
    app.processEvents()


def test_navigation_history_is_scoped_to_project_and_dataset(tmp_path, monkeypatch):
    app = QApplication.instance() or QApplication([])
    settings = QSettings(str(tmp_path / "navigation.ini"), QSettings.Format.IniFormat)
    monkeypatch.setattr(analyses_page, "QSettings", lambda *_: settings)
    page = analyses_page.AnalysesPage(DatabaseManager(tmp_path / "db"))
    first = create_project(tmp_path, "First")
    second = create_project(tmp_path, "Second")
    first.config["input"]["dataset_id"] = "original"
    page.set_project(first)
    navigator = page.module_tabs
    navigator.open("Gene Ontology")
    page.preview.setRowCount(1)
    page.go_page.summary.setText("First project result")
    page.gsea_page.compare_table.setRowCount(1)
    page.gsea_page.comparison_root = first.root
    comparison = page.experiment_comparison_page
    view = next(iter(comparison.views.values()))
    view.set_frame(pd.DataFrame({"Source": ["First project"]}))
    page.set_project(second)
    assert navigator.currentWidget() is navigator.home_page
    assert not navigator.back_button.isEnabled()
    assert page.preview.rowCount() == 0 and page.go_page.summary.text() == "No results available."
    assert page.gsea_page.comparison_root is None and page.gsea_page.compare_table.rowCount() == 0
    assert view.frame.empty
    page.set_project(first)
    assert navigator.currentWidget() is page.go_page
    first.config["input"]["dataset_id"] = "replacement"
    page.set_project(first)
    assert navigator.currentWidget() is navigator.home_page
    assert not navigator.back_button.isEnabled()
    page.set_project(None)
    page.close()
    app.processEvents()
