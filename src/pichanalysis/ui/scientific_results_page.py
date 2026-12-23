from pathlib import Path
import pandas as pd
from PySide6.QtCore import Qt
from PySide6.QtGui import QDesktopServices
from PySide6.QtCore import QUrl
from PySide6.QtWidgets import QComboBox,QFileDialog,QHBoxLayout,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem,QTabWidget,QVBoxLayout,QWidget
from ..core.consolidated_report import discover_runs
from ..core.scientific_figures import catalog,export_figure

class ScientificResultsPage(QWidget):
    def __init__(self):
        super().__init__();self.project=None;self.figures=[];self.runs=[]
        bar=QHBoxLayout();self.module=QComboBox();self.module.addItem("All analyses","");self.query=QLineEdit();self.query.setPlaceholderText("Filter project results, runs, figures or tables");self.refresh=QPushButton("Refresh frozen results")
        for item in (self.module,self.query,self.refresh):bar.addWidget(item)
        self.figures_table=QTableWidget();self.results_table=QTableWidget();tabs=QTabWidget();tabs.addTab(self.figures_table,"Scientific Figures");tabs.addTab(self.results_table,"Integrated Results")
        actions=QHBoxLayout();self.open=QPushButton("Open selected artifact");self.export=QPushButton("Export selected figure and data…");actions.addWidget(self.open);actions.addWidget(self.export)
        self.status=QLabel("Open a project.");self.status.setWordWrap(True);layout=QVBoxLayout(self);layout.addLayout(bar);layout.addWidget(tabs,1);layout.addLayout(actions);layout.addWidget(self.status)
        self.refresh.clicked.connect(self.reload);self.module.currentIndexChanged.connect(self.render);self.query.textChanged.connect(self.render);self.open.clicked.connect(self._open);self.export.clicked.connect(self._export);self.tabs=tabs
    def set_project(self,project):self.project=project;self.reload()
    def reload(self):
        if not self.project:return
        self.figures=catalog(self.project);self.runs=discover_runs(self.project);current=self.module.currentData();self.module.blockSignals(True);self.module.clear();self.module.addItem("All analyses","")
        for value in sorted({run.module for run in self.runs}):self.module.addItem(value.replace("_"," ").title(),value)
        self.module.setCurrentIndex(max(0,self.module.findData(current)));self.module.blockSignals(False);self.render()
    def render(self):
        module=self.module.currentData() or "";needle=self.query.text().casefold().strip();figures=[item for item in self.figures if (not module or item.module==module) and (not needle or needle in f"{item.module} {item.run_id} {item.label}".casefold())]
        headers=("Analysis","Run","Figure","Format","Representation","Associated data","Snapshot");self.figures_table.setColumnCount(len(headers));self.figures_table.setHorizontalHeaderLabels(headers);self.figures_table.setRowCount(len(figures))
        for row,item in enumerate(figures):
            values=(item.module,item.run_id,item.label,item.format,item.representation,len(item.data_files),item.provenance.get("snapshot",""))
            for column,value in enumerate(values):self.figures_table.setItem(row,column,QTableWidgetItem(str(value)))
            self.figures_table.item(row,0).setData(Qt.ItemDataRole.UserRole,item)
        runs=[item for item in self.runs if (not module or item.module==module) and (not needle or needle in f"{item.module} {item.run_id} {item.status}".casefold())];headers=("Analysis","Run","Date","Snapshot","Status","Tables","Figures","Input lineage");self.results_table.setColumnCount(len(headers));self.results_table.setHorizontalHeaderLabels(headers);self.results_table.setRowCount(len(runs))
        for row,item in enumerate(runs):
            values=(item.label,item.run_id,item.run_date,item.snapshot,item.status,sum(x.kind=="table" for x in item.artifacts),sum(x.kind=="figure" for x in item.artifacts),item.input_lineage)
            for column,value in enumerate(values):self.results_table.setItem(row,column,QTableWidgetItem(str(value)))
            self.results_table.item(row,0).setData(Qt.ItemDataRole.UserRole,item)
        self.status.setText(f"{len(figures)} frozen figures and {len(runs)} historical result runs. No analysis was recalculated.")
    def _selected(self):
        table=self.tabs.currentWidget();item=table.item(table.currentRow(),0) if table.currentRow()>=0 else None;return item.data(Qt.ItemDataRole.UserRole) if item else None
    def _open(self):
        item=self._selected();path=item.path if hasattr(item,"path") else item.source_path if item else None
        if path:QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))
    def _export(self):
        item=self._selected()
        if not hasattr(item,"figure_id"):return self.status.setText("Select a figure to export its frozen image, associated data and provenance.")
        parent=QFileDialog.getExistingDirectory(self,"Choose figure export parent folder")
        if parent:export_figure(item,Path(parent)/f"{item.module}_{item.run_id}_{item.path.stem}")
    def is_running(self):return False
