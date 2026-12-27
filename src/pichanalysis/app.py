from __future__ import annotations

import sys
import time

from PySide6.QtCore import QSettings, Qt, QTimer
from PySide6.QtGui import QActionGroup, QColor, QIcon, QPalette, QPixmap
from PySide6.QtWidgets import QApplication, QSplashScreen, QStyleFactory

from .core.resources import branding_asset
from .ui.main_window import MainWindow
from .ui.compact_controls import install_compact_controls


def show_branded_window(application: QApplication, minimum_splash_ms: int = 3000) -> tuple[MainWindow, QSplashScreen]:
    """Keep the splash visible for at least the minimum or until startup ends."""
    install_compact_controls(application)
    icon = QIcon(str(branding_asset("icon.ico")))
    if icon.isNull():
        raise RuntimeError("PichAnalysis icon could not be loaded.")
    application.setWindowIcon(icon)
    pixmap = QPixmap(str(branding_asset("splash.png")))
    if pixmap.isNull():
        raise RuntimeError("PichAnalysis splash image could not be loaded.")
    pixmap = pixmap.scaled(1000, 600, Qt.KeepAspectRatio, Qt.SmoothTransformation)
    splash = QSplashScreen(pixmap)
    splash.setWindowIcon(icon)
    splash.show()
    application.processEvents()
    shown_at = time.monotonic()

    window = MainWindow()
    window.setWindowIcon(icon)
    _configure_appearance(application, window)

    def reveal() -> None:
        window.showMaximized()
        splash.finish(window)

    remaining_ms = max(0, minimum_splash_ms - int((time.monotonic() - shown_at) * 1000))
    QTimer.singleShot(remaining_ms, reveal)
    return window, splash


def _configure_appearance(application: QApplication, window: MainWindow) -> None:
    settings = QSettings("PichAnalysis", "PichAnalysis")
    schemes = {
        "Light": Qt.ColorScheme.Light,
        "Dark": Qt.ColorScheme.Dark,
        "System": Qt.ColorScheme.Unknown,
    }
    saved = settings.value("appearance", "System", type=str)
    current = saved if saved in schemes else "System"
    hints = application.styleHints()
    system_palette = application.palette()

    def set_scheme(name):
        if hasattr(hints,"setColorScheme"):
            hints.setColorScheme(schemes[name])
            return
        if name == "System":
            application.setPalette(system_palette)
            return
        style = QStyleFactory.create("Fusion")
        palette = style.standardPalette()
        if name == "Dark":
            role = QPalette.ColorRole
            for key, color in {
                role.Window: "#25282c", role.WindowText: "#f2f3f5", role.Base: "#181a1d",
                role.AlternateBase: "#292c31", role.Text: "#f2f3f5", role.Button: "#30343a",
                role.ButtonText: "#f2f3f5", role.ToolTipBase: "#333841", role.ToolTipText: "#f2f3f5",
                role.Highlight: "#366ab3", role.HighlightedText: "#ffffff", role.Link: "#8cbcff",
            }.items():
                palette.setColor(key,QColor(color))
            for key in (role.WindowText,role.Text,role.ButtonText):
                palette.setColor(QPalette.ColorGroup.Disabled,key,QColor("#9ca3ad"))
        application.setPalette(palette)

    set_scheme(current)
    menu = window.menuBar().addMenu("Appearance")
    group = QActionGroup(menu)
    for name in schemes:
        action = menu.addAction(name)
        action.setCheckable(True)
        action.setChecked(name == current)
        group.addAction(action)

    def apply(action) -> None:
        name = action.text()
        set_scheme(name)
        settings.setValue("appearance", name)

    group.triggered.connect(apply)

def main() -> int:
    if len(sys.argv) >= 3 and sys.argv[1] == "--release-smoke":
        from pathlib import Path
        from .release_smoke import run_packaged_smoke

        return run_packaged_smoke(Path(sys.argv[2]),
            simulate_missing_r="--simulate-missing-r" in sys.argv[3:])
    if sys.platform == "win32":
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("PichAnalysis.Desktop")
        create_mutex = ctypes.windll.kernel32.CreateMutexW
        create_mutex.argtypes = (ctypes.c_void_p, ctypes.c_int, ctypes.c_wchar_p)
        create_mutex.restype = ctypes.c_void_p
        create_mutex(None, False, "PichAnalysis.Desktop.InstallGuard")
    application = QApplication.instance() or QApplication(sys.argv)
    application.setApplicationName("PichAnalysis")
    window, splash = show_branded_window(application)
    return application.exec()

