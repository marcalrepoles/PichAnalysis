"""Optional updates with background I/O and an explicit installation decision."""
from datetime import date, timedelta
from threading import Event
from urllib.error import HTTPError, URLError

from PySide6.QtCore import QObject, QSettings, QThread, QTimer, QUrl, Signal, Slot, Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import QApplication, QDialog, QLabel, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QVBoxLayout

from ..core.updates import DownloadCancelled, check_for_update, download_installer, installer_matches, platform_target
from ..version import __version__
from .dialog_folders import remembered_directory


class UpdateJob(QThread):
    result = Signal(object)
    failed = Signal(str)
    progress = Signal(object, object)

    def __init__(self, owner, work):
        super().__init__(owner)
        self.work = work
        self.cancelled = Event()

    def run(self):
        try:
            self.result.emit(self.work(self))
        except DownloadCancelled:
            self.failed.emit("Download canceled.")
        except HTTPError as error:
            if error.code in {403,429}:
                self.failed.emit("GitHub access is restricted or rate limited. Try again later.")
            else:
                self.failed.emit(f"GitHub could not provide the requested update resource (HTTP {error.code}).")
        except (URLError, TimeoutError):
            self.failed.emit("Could not reach GitHub. Check your connection and try again.")
        except Exception as error:
            self.failed.emit(str(error))


class UpdateController(QObject):
    def __init__(self, window):
        super().__init__(window)
        self.window = window
        self.settings = QSettings("PichAnalysis", "PichAnalysis")
        self.job = None
        menu = window.menuBar().addMenu("Updates")
        check = menu.addAction("Check for updates")
        check.triggered.connect(lambda: self.check(manual=True))
        automatic = menu.addAction("Automatically check for updates")
        automatic.setCheckable(True)
        automatic.setChecked(self.settings.value("updates/automatic", True, type=bool))
        automatic.toggled.connect(lambda enabled: self.settings.setValue("updates/automatic", enabled))
        self.notice = QPushButton("Update available")
        window.statusBar().addPermanentWidget(self.notice)
        self.notice.hide()
        self.notice.clicked.connect(self.show_update)
        self.update = None
        QTimer.singleShot(5000, self.check)

    def _start(self, work, success, failure, progress=None):
        self.job = UpdateJob(self, work)
        self.callbacks = success, failure, progress
        self.job.result.connect(self._result, Qt.ConnectionType.QueuedConnection)
        self.job.failed.connect(self._failure, Qt.ConnectionType.QueuedConnection)
        self.job.progress.connect(self._progress, Qt.ConnectionType.QueuedConnection)
        self.job.finished.connect(self._finished)
        self.job.finished.connect(self.job.deleteLater)
        self.job.start()

    def _finished(self):
        self.job = None

    @Slot(object)
    def _result(self, value):
        self.callbacks[0](value)

    @Slot(str)
    def _failure(self, error):
        self.callbacks[1](error)

    @Slot(object, object)
    def _progress(self, done, total):
        callback = self.callbacks[2]
        if callback:
            callback(done,total)

    def busy(self):
        return bool(self.job and self.job.isRunning())

    def check(self, manual=False):
        if self.job:
            return
        today = date.today()
        if not manual:
            if not self.settings.value("updates/automatic", True, type=bool):
                return
            try:
                last = date.fromisoformat(self.settings.value("updates/last_check", "", type=str))
                if today - last < timedelta(days=1):
                    return
            except ValueError:
                pass
        self.settings.setValue("updates/last_check", today.isoformat())
        if manual:
            self.window.statusBar().showMessage("Checking for updates…")

        def result(update):
            self.update = update
            self.notice.setVisible(update is not None)
            if manual:
                self.window.statusBar().showMessage(
                    "Update available." if update else "You have the latest stable version.", 8000)

        self._start(lambda _: check_for_update(__version__), result,
                    lambda error: self.window.statusBar().showMessage(f"Update check unavailable: {error}",10000)
                    if manual else None)

    def show_update(self):
        if not self.update or self.job:
            return
        update = self.update
        dialog = QDialog(self.window)
        dialog.setWindowTitle("PichAnalysis update")
        layout = QVBoxLayout(dialog)
        item = update.installer
        details = (f"{item.name}\nDownload size: {item.size:,} bytes" if item else
                   "No compatible installer is available for this platform.")
        layout.addWidget(QLabel(f"Installed version: {__version__}\nAvailable version: {update.version}\n{details}"))
        notes = QPlainTextEdit(update.notes or "No release notes provided.")
        notes.setReadOnly(True)
        layout.addWidget(notes)
        status = QLabel()
        status.setWordWrap(True)
        layout.addWidget(status)
        bar = QProgressBar()
        bar.hide()
        layout.addWidget(bar)
        download = QPushButton("Download update")
        cancel = QPushButton("Cancel download")
        later = QPushButton("Later")
        folder_button = QPushButton("Open download folder")
        install = QPushButton("Install update")
        for widget in (download,cancel,folder_button,install,later):
            layout.addWidget(widget,0,Qt.AlignmentFlag.AlignLeft)
        download.setEnabled(item is not None)
        cancel.hide()
        folder_button.hide()
        install.hide()
        later.clicked.connect(dialog.reject)

        def start():
            if self.job:
                return
            folder = remembered_directory(dialog,"update_download","Choose installer download folder")
            if not folder:
                return
            download.setEnabled(False)
            cancel.show()
            bar.setRange(0,100)
            bar.setValue(0)
            bar.show()
            status.setText(f"Downloading {item.name}…")

            def progress(done,total):
                bar.setValue(done*100//total)
                status.setText(f"{done:,} / {total:,} bytes")

            def done(path):
                cancel.hide()
                bar.setValue(100)
                status.setText("Installer downloaded and verified.")
                folder_button.show()
                folder_button.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(path.parent))))
                install.show()
                install.clicked.connect(lambda: self.install(dialog,path,item))
                later.setText("Install later")

            def failed(error):
                cancel.hide()
                download.setEnabled(True)
                status.setText(error)

            self._start(lambda job: download_installer(item,folder,cancelled=job.cancelled.is_set,
                        progress=job.progress.emit),done,failed,progress)

        cancel.clicked.connect(lambda: self.job.cancelled.set() if self.job else None)
        download.clicked.connect(start)
        dialog.finished.connect(lambda _:self.job.cancelled.set() if self.job else None)
        dialog.exec()

    def install(self, dialog, path, item):
        target = platform_target()
        if self.window._operation_in_progress() or self.busy():
            QMessageBox.information(dialog,"Operation in progress","Wait for current operations to finish before installing.")
            return
        if (item.os,item.arch) != target and not (target[0]=="macos" and item.os=="macos" and item.arch=="universal"):
            QMessageBox.warning(dialog,"Incompatible installer","This installer is incompatible with this computer.")
            return
        instructions = ("Close PichAnalysis, then drag PichAnalysis.app from the disk image into Applications and choose Replace."
                        if target[0]=="macos" else
                        "PichAnalysis will close normally and open the installer. Save your work before continuing.")
        if QMessageBox.question(dialog,"Install update",instructions)!=QMessageBox.StandardButton.Yes:
            return
        if not installer_matches(path,item):
            QMessageBox.warning(dialog,"Invalid installer","Installer size or SHA-256 verification failed.")
            return
        app=QApplication.instance()
        previous=app.quitOnLastWindowClosed()
        app.setQuitOnLastWindowClosed(False)
        try:
            dialog.accept()
            if not self.window.close():
                return
            if QDesktopServices.openUrl(QUrl.fromLocalFile(str(path))):
                app.quit()
            else:
                self.window.show()
                self.window._configure_log()
                QMessageBox.warning(self.window,"Installer could not open",f"Open this verified installer manually: {path}")
        finally:
            app.setQuitOnLastWindowClosed(previous)
