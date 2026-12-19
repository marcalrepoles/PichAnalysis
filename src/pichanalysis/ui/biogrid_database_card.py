from __future__ import annotations

import json
import shutil
import threading
from PySide6.QtCore import QThread,Signal
from PySide6.QtWidgets import QComboBox,QGroupBox,QHBoxLayout,QLabel,QLineEdit,QMessageBox,QProgressBar,QPushButton,QVBoxLayout

from ..core.biogrid_database import BioGridCancelled


class BioGridDownloadWorker(QThread):
    progress=Signal(dict);succeeded=Signal(str);failed=Signal(str);canceled=Signal(str)
    def __init__(self,database,version,taxonomy_ids):super().__init__();self.database=database;self.version=version;self.taxonomy_ids=taxonomy_ids;self._cancel=threading.Event()
    def run(self):
        try:self.succeeded.emit(str(self.database.download(version=self.version,taxonomy_ids=self.taxonomy_ids,cancel_requested=self._cancel.is_set,progress=self.progress.emit)))
        except BioGridCancelled as error:self.canceled.emit(str(error))
        except Exception as error:self.failed.emit(str(error))
    def cancel(self):self._cancel.set()


class BioGridDatabaseCard(QGroupBox):
    def __init__(self,manager,parent=None):
        super().__init__("BioGRID",parent);self.database=manager.biogrid;self.worker=None;layout=QVBoxLayout(self)
        self.version=QComboBox();self.version.setEditable(True);self.version.addItems(("LATEST","5.0.264"));self.taxonomy=QLineEdit();self.taxonomy.setPlaceholderText("Optional comma-separated NCBI Taxonomy IDs; blank installs all organisms")
        self.snapshot=QComboBox();layout.addWidget(QLabel("Release"));layout.addWidget(self.version);layout.addWidget(QLabel("Organisms"));layout.addWidget(self.taxonomy);layout.addWidget(QLabel("Installed snapshot"));layout.addWidget(self.snapshot)
        self.state=QLabel();self.details=QLabel();self.details.setWordWrap(True);self.progress=QProgressBar();self.progress.setRange(0,1);self.progress_text=QLabel("No download is running.")
        for widget in (self.state,self.details,self.progress,self.progress_text):layout.addWidget(widget)
        actions=QHBoxLayout();self.buttons={name:QPushButton(name) for name in ("Download","Update","Cancel","Verify","Remove","Remove all","Reinstall","Details")}
        for button in self.buttons.values():actions.addWidget(button)
        layout.addLayout(actions);self.buttons["Download"].clicked.connect(self.start);self.buttons["Update"].clicked.connect(self.start);self.buttons["Reinstall"].clicked.connect(self.start);self.buttons["Cancel"].clicked.connect(self.cancel);self.buttons["Verify"].clicked.connect(self.verify);self.buttons["Remove"].clicked.connect(self.remove);self.buttons["Remove all"].clicked.connect(self.remove_all);self.buttons["Details"].clicked.connect(self.show_details);self.refresh()
    def _taxa(self):return tuple(value.strip() for value in self.taxonomy.text().split(",") if value.strip())
    def start(self):
        if self.worker and self.worker.isRunning():return
        self.worker=BioGridDownloadWorker(self.database,self.version.currentText().strip(),self._taxa());self.worker.progress.connect(self._progress);self.worker.succeeded.connect(self._finished);self.worker.failed.connect(self._failed);self.worker.canceled.connect(self._canceled);self.worker.start();self.refresh()
    def cancel(self):
        if self.worker:self.progress_text.setText("Cancellation requested; the active snapshot will remain unchanged.");self.worker.cancel()
    def _progress(self,payload):
        done=int(payload.get("bytes_downloaded",payload.get("done",0)));total=int(payload.get("bytes_total",payload.get("total",0)))
        if total:self.progress.setRange(0,total);self.progress.setValue(done)
        else:self.progress.setRange(0,0)
        self.progress_text.setText(f"{payload.get('stage','Processing').title()}: {done} / {total or 'unknown'}")
    def _finished(self,_):self.worker=None;self.progress_text.setText("Snapshot verified and activated.");self.refresh()
    def _failed(self,message):self.worker=None;self.progress_text.setText("Update failed; the previous snapshot remains active.");self.refresh();QMessageBox.warning(self,"BioGRID update failed",message)
    def _canceled(self,message):self.worker=None;self.progress.setRange(0,1);self.progress.setValue(0);self.progress_text.setText(message);self.refresh()
    def verify(self):QMessageBox.information(self,"BioGRID integrity","All recorded SHA-256 hashes match." if self.database.verify() else "Integrity verification failed or no active snapshot exists.")
    def remove(self):
        sid=self.snapshot.currentText()
        if sid and QMessageBox.warning(self,"Remove BioGRID snapshot",f"Remove snapshot {sid}? Historical reproduction may require it. Projects, results, and reproduction packages are never removed.",QMessageBox.StandardButton.Yes|QMessageBox.StandardButton.No)==QMessageBox.StandardButton.Yes:self.database.remove_snapshot(sid);self.refresh()
    def remove_all(self):
        if QMessageBox.warning(self,"Remove BioGRID","Remove all BioGRID snapshots? Historical reproduction may be limited. Projects, results, and reproduction packages are never removed.",QMessageBox.StandardButton.Yes|QMessageBox.StandardButton.No)==QMessageBox.StandardButton.Yes:self.database.remove_all();self.refresh()
    def show_details(self):QMessageBox.information(self,"BioGRID details",json.dumps(self.database.manifest(),indent=2,ensure_ascii=False,default=str) or "No installed snapshot.")
    def refresh(self):
        active=self.database.active_snapshot();manifest=self.database.manifest(active);running=bool(self.worker and self.worker.isRunning());selected=self.snapshot.currentText();self.snapshot.clear()
        if self.database.snapshots.is_dir():self.snapshot.addItems(sorted((path.name for path in self.database.snapshots.iterdir() if path.is_dir()),reverse=True))
        self.snapshot.setCurrentText(selected or (active.name if active else ""));anchor=self.database.root.parent if self.database.root.parent.exists() else self.database.root.parent.parent;free=shutil.disk_usage(anchor).free;installed=sum(path.stat().st_size for path in active.rglob("*") if path.is_file()) if active else 0
        self.state.setText(f"Status: {'Downloading' if running else self.database.state()}");types=", ".join(name for name in ("physical" if manifest.get("physical_count") else "","genetic" if manifest.get("genetic_count") else "") if name) or "Unknown"
        self.details.setText(f"Version: {manifest.get('version','Unknown')}\nRelease date: {manifest.get('release_date','Unknown')}\nLicense: MIT License\nFormat: BioGRID TAB 3.0\nDownload size: 188.98 MB for ORGANISM-LATEST at last confirmation\nEstimated storage: Unknown\nAvailable space: {free/1024**3:.1f} GiB\nInstalled size: {installed/1024**2:.1f} MiB\nInstalled organisms: {', '.join(manifest.get('organisms',[])) or 'Unknown'}\nInteraction types: {types}\nIntegrity: {'Verified' if active and self.database.verify() else 'Not verified'}\nLocation: {self.database.root}")
        self.buttons["Download"].setEnabled(not running and not active);self.buttons["Update"].setEnabled(not running and bool(active));self.buttons["Reinstall"].setEnabled(not running and bool(active));self.buttons["Cancel"].setEnabled(running);self.buttons["Verify"].setEnabled(not running and bool(active));self.buttons["Remove"].setEnabled(not running and self.snapshot.count()>0);self.buttons["Remove all"].setEnabled(not running and self.database.root.is_dir());self.buttons["Details"].setEnabled(not running)
    def is_running(self):return bool(self.worker and self.worker.isRunning())
