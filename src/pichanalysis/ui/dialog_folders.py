"""Remember file dialog folders independently for each workflow."""
from pathlib import Path

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QFileDialog


def remembered_file(parent, operation, title, suggested="", filters="", *, save=False):
    settings = QSettings("PichAnalysis", "PichAnalysis")
    key = f"folders/{operation}"
    stored = settings.value(key, "", type=str)
    initial = suggested
    if stored and Path(stored).is_dir():
        initial = str(Path(stored) / Path(suggested).name) if suggested else stored
    elif not initial:
        initial = str(Path.home())
    dialog = QFileDialog.getSaveFileName if save else QFileDialog.getOpenFileName
    filename, selection = dialog(parent, title, initial, filters)
    if filename:
        folder = Path(filename).resolve().parent
        if folder.is_dir():
            settings.setValue(key, str(folder))
    return filename, selection
