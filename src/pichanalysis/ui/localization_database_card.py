from __future__ import annotations

import json
import shutil
import threading
from PySide6.QtCore import QThread, Signal
from PySide6.QtWidgets import (QCheckBox, QComboBox, QGroupBox, QHBoxLayout, QLabel,
    QMessageBox, QProgressBar, QPushButton, QVBoxLayout)

from ..core.localization_database import COMPARTMENTS_CHANNELS, COMPARTMENTS_ORGANISMS, LocalizationCancelled


class LocalizationDownloadWorker(QThread):
    progress = Signal(dict); succeeded = Signal(str); failed = Signal(str); canceled = Signal(str)
    def __init__(self, database, organism, channels):
        super().__init__(); self.database=database; self.organism=organism; self.channels=channels; self._cancel=threading.Event()
    def run(self):
        try:self.succeeded.emit(str(self.database.download(organism=self.organism, channels=self.channels,
            cancel_requested=self._cancel.is_set, progress=self.progress.emit)))
        except LocalizationCancelled as error:self.canceled.emit(str(error))
        except Exception as error:self.failed.emit(str(error))
    def cancel(self):self._cancel.set()


class LocalizationDatabaseCard(QGroupBox):
    def __init__(self, manager, database_id, parent=None):
        title = "Human Protein Atlas — Subcellular" if database_id == "hpa" else "COMPARTMENTS"
        super().__init__(title, parent); self.database=getattr(manager,database_id); self.database_id=database_id
        self.worker=None; layout=QVBoxLayout(self); self.state_label=QLabel(); self.details_label=QLabel(); self.details_label.setWordWrap(True)
        self.organism=QComboBox(); self.organism.addItems(["human"] if database_id=="hpa" else list(COMPARTMENTS_ORGANISMS))
        layout.addWidget(QLabel("Organism")); layout.addWidget(self.organism); self.channels={}
        if database_id=="compartments":
            for channel in COMPARTMENTS_CHANNELS:
                box=QCheckBox(channel.replace("textmining","text mining").title()); box.setChecked(channel=="integrated")
                self.channels[channel]=box; layout.addWidget(box)
        self.snapshot_selector=QComboBox();layout.addWidget(QLabel("Installed snapshot"));layout.addWidget(self.snapshot_selector)
        self.progress=QProgressBar(); self.progress.setRange(0,1); self.progress_text=QLabel("No download is running.")
        actions=QHBoxLayout(); self.buttons={name:QPushButton(name) for name in
            ("Download","Update","Cancel","Verify","Remove","Remove all","Reinstall","Details")}
        for button in self.buttons.values():actions.addWidget(button)
        for widget in (self.state_label,self.details_label,self.progress,self.progress_text):layout.addWidget(widget)
        layout.addLayout(actions)
        self.buttons["Download"].clicked.connect(self.start); self.buttons["Update"].clicked.connect(self.start)
        self.buttons["Reinstall"].clicked.connect(self.start); self.buttons["Cancel"].clicked.connect(self.cancel)
        self.buttons["Verify"].clicked.connect(self.verify); self.buttons["Remove"].clicked.connect(self.remove)
        self.buttons["Remove all"].clicked.connect(self.remove_all)
        self.buttons["Details"].clicked.connect(self.show_details); self.organism.currentTextChanged.connect(self._organism_changed)
        self.refresh()
    def _organism_changed(self, organism):
        if "experiments" in self.channels:self.channels["experiments"].setEnabled(organism=="human")
    def start(self):
        if self.worker and self.worker.isRunning():return
        channels=tuple(name for name,box in self.channels.items() if box.isChecked())
        self.worker=LocalizationDownloadWorker(self.database,self.organism.currentText(),channels)
        self.worker.progress.connect(self._progress);self.worker.succeeded.connect(self._finished);self.worker.failed.connect(self._failed);self.worker.canceled.connect(self._canceled);self.worker.start();self.refresh()
    def cancel(self):
        if self.worker:self.progress_text.setText("Cancellation requested; the active snapshot will remain unchanged.");self.worker.cancel()
    def _progress(self,payload):
        done=int(payload.get("bytes_downloaded",payload.get("done",0)));total=int(payload.get("bytes_total",payload.get("total",0)))
        if total:self.progress.setRange(0,total);self.progress.setValue(done)
        else:self.progress.setRange(0,0)
        self.progress_text.setText(f"{payload.get('stage','Processing').title()}: {payload.get('component','')} — {done} / {total or 'unknown'} bytes")
    def _finished(self,_):self.worker=None;self.progress_text.setText("Snapshot verified and activated.");self.refresh()
    def _failed(self,message):self.worker=None;self.progress_text.setText("Update failed; the previous snapshot remains active.");self.refresh();QMessageBox.warning(self,"Database update failed",message)
    def _canceled(self,message):self.worker=None;self.progress.setRange(0,1);self.progress.setValue(0);self.progress_text.setText(message);self.refresh()
    def verify(self):QMessageBox.information(self,"Integrity verification","All recorded SHA-256 hashes match." if self.database.verify() else "Integrity verification failed or no active snapshot exists.")
    def remove(self):
        snapshot_id=self.snapshot_selector.currentText()
        if not snapshot_id:return
        answer=QMessageBox.warning(self,"Remove database snapshot",f"Remove snapshot {snapshot_id}? This may affect historical reproducibility. Scientific results, projects, and reproduction packages are never removed. Continue?",QMessageBox.StandardButton.Yes|QMessageBox.StandardButton.No)
        if answer==QMessageBox.StandardButton.Yes:self.database.remove_snapshot(snapshot_id);self.refresh()
    def remove_all(self):
        answer=QMessageBox.warning(self,"Remove all database snapshots","Remove every snapshot of this optional database? This may affect historical reproducibility. Scientific results, projects, and reproduction packages are never removed.",QMessageBox.StandardButton.Yes|QMessageBox.StandardButton.No)
        if answer==QMessageBox.StandardButton.Yes:self.database.remove_all();self.refresh()
    def show_details(self):QMessageBox.information(self,"Database details",json.dumps(self.database.manifest(),indent=2,ensure_ascii=False,default=str) or "No installed snapshot.")
    def refresh(self):
        active=self.database.active_snapshot();manifest=self.database.manifest(active);running=bool(self.worker and self.worker.isRunning())
        selected=self.snapshot_selector.currentText();self.snapshot_selector.blockSignals(True);self.snapshot_selector.clear()
        if self.database.snapshots.is_dir():self.snapshot_selector.addItems(sorted((path.name for path in self.database.snapshots.iterdir() if path.is_dir()),reverse=True))
        if selected:self.snapshot_selector.setCurrentText(selected)
        elif active:self.snapshot_selector.setCurrentText(active.name)
        self.snapshot_selector.blockSignals(False)
        _,_,free=shutil.disk_usage(self.database.root.parent if self.database.root.parent.exists() else self.database.root.parent.parent)
        installed=sum(path.stat().st_size for path in active.rglob("*") if path.is_file()) if active else 0
        self.state_label.setText(f"Status: {'Downloading' if running else self.database.state()}")
        self.details_label.setText(f"Version: {manifest.get('version','Unknown')}\nLicense: CC BY 4.0\nDownload size: Unknown\nEstimated storage: Unknown\nAvailable space: {free/1024**3:.1f} GiB\nInstalled size: {installed/1024**2:.1f} MiB\nLocation: {self.database.root}")
        self.buttons["Download"].setEnabled(not running and not active);self.buttons["Update"].setEnabled(not running and bool(active));self.buttons["Reinstall"].setEnabled(not running and bool(active));self.buttons["Cancel"].setEnabled(running)
        self.buttons["Verify"].setEnabled(not running and bool(active));self.buttons["Remove"].setEnabled(not running and self.snapshot_selector.count()>0);self.buttons["Details"].setEnabled(not running)
        self.buttons["Remove all"].setEnabled(not running and self.database.root.is_dir())
    def is_running(self):return bool(self.worker and self.worker.isRunning())
