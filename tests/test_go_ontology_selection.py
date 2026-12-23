import os

os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
from PySide6.QtWidgets import QApplication

from pichanalysis.ui.go_page import GOPage


def test_go_ontology_checkboxes_default_combinations_and_empty_guard():
    app=QApplication.instance() or QApplication([])
    page=GOPage();emitted=[];page.run_requested.connect(emitted.append)
    assert [key for key,box in page.ontology_checks.items() if box.isChecked()]==["BP","MF","CC"]
    page.ontology_checks["MF"].setChecked(False);page._emit_run()
    assert emitted[-1]["ontologies"]==["BP","CC"]
    for checkbox in page.ontology_checks.values():checkbox.setChecked(False)
    page._emit_run()
    assert len(emitted)==1
    assert "Select at least one ontology" in page.readiness.text()
