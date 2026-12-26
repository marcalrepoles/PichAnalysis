"""Remember file dialog folders independently for each workflow."""
from pathlib import Path

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QFileDialog


def remembered_directory(parent, operation, title):
    settings = QSettings("PichAnalysis", "PichAnalysis")
    key = f"folders/{operation}"
    stored = settings.value(key, "", type=str)
    initial = stored if stored and Path(stored).is_dir() else str(Path.home())
    folder = QFileDialog.getExistingDirectory(parent, title, initial)
    if folder:
        settings.setValue(key, folder)
    return folder


def remembered_file(parent, operation, title, suggested="", filters="", *, save=False):
    settings = QSettings("PichAnalysis", "PichAnalysis")
    key = f"folders/{operation}"
    stored = settings.value(key, "", type=str)
    initial = suggested
    if stored and Path(stored).is_dir():
        initial = str(Path(stored) / Path(suggested).name) if suggested else stored
    elif not suggested or not (Path(suggested).is_absolute() and Path(suggested).parent.is_dir()):
        initial = str(Path.home() / Path(suggested).name) if suggested else str(Path.home())
    dialog = QFileDialog.getSaveFileName if save else QFileDialog.getOpenFileName
    filename, selection = dialog(parent, title, initial, filters)
    if filename:
        folder = Path(filename).resolve().parent
        if folder.is_dir():
            settings.setValue(key, str(folder))
    return filename, selection


def remembered_save(parent, operation, title, suggested="", filters=""):
    return remembered_file(parent, operation, title, suggested, filters, save=True)
