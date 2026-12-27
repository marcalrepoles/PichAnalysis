from pathlib import Path
import pandas as pd
from .compact_controls import ActionBar
from PySide6.QtCore import Qt,QThread,Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtCore import QUrl
from PySide6.QtWidgets import QComboBox,QFileDialog,QHBoxLayout,QInputDialog,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem,QTabWidget,QVBoxLayout,QWidget
from .frozen_figure_export import regenerate_frequency
from .dialog_folders import remembered_directory
from ..core.consolidated_report import discover_runs
from ..core.scientific_figures import catalog,export_figure
from ..core.frozen_enrichment_figures import RECIPES,regenerate_enrichment
from ..core.r_runtime import RRuntime


class EnrichmentFigureWorker(QThread):
    succeeded=Signal(str)
    failed=Signal(str)

    def __init__(self, project, run, recipe, parent, owner):
        super().__init__(owner)
        self.arguments=(project,run,recipe,parent,RRuntime())

    def run(self):
        try:
            self.succeeded.emit(str(regenerate_enrichment(*self.arguments)))
        except Exception as error:
            self.failed.emit(str(error))

class ScientificResultsPage(QWidget):
    def __init__(self):
        super().__init__();self.project=None;self.figures=[];self.runs=[]
        bar=QHBoxLayout();self.module=QComboBox();self.module.addItem("All analyses","");self.query=QLineEdit();self.query.setPlaceholderText("Filter project results, runs, figures or tables");self.refresh=QPushButton("Refresh frozen results")
        for item in (self.module,self.query,self.refresh):bar.addWidget(item)
        self.figures_table=QTableWidget();self.results_table=QTableWidget();tabs=QTabWidget();tabs.addTab(self.figures_table,"Scientific Figures");tabs.addTab(self.results_table,"Integrated Results")
        actions = ActionBar();self.open=QPushButton("Open selected artifact");self.export=QPushButton("Export selected figure and data…");actions.addWidget(self.open);actions.addWidget(self.export)
        self.status=QLabel("Open a project.");self.status.setWordWrap(True);layout=QVBoxLayout(self);layout.addLayout(bar);layout.addWidget(tabs,1);layout.addLayout(actions);layout.addWidget(self.status)
        self.regenerate=QPushButton("Regenerate figures…")
        self.worker=None
        actions.addWidget(self.regenerate)
        actions.addStretch()
        self.regenerate.clicked.connect(self._regenerate)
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
        parent=remembered_directory(self,"graph_export","Choose figure export parent folder")
        if parent:export_figure(item,Path(parent)/f"{item.module}_{item.run_id}_{item.path.stem}")
    def _regenerate(self):
        if self.is_running():return
        run=self._selected()
        if not hasattr(run,"source_path"):
            return self.status.setText("Select a frozen run in Integrated Results.")
        choices={}
        known_labels=("Description","name","Pathway","Subcompartment","MitoPathway","InterPro_ID","Pfam_ID","complex_name","display_name")
        known_counts=("Protein_count","gene_count","Gene_count","target_member_count","Target_count")
        for candidate in sorted(run.source_path.rglob("*frequency*.csv")):
            try:
                columns=pd.read_csv(candidate,nrows=0).columns
            except (OSError,ValueError):
                continue
            label=next((key for key in known_labels if key in columns),None)
            count=next((key for key in known_counts if key in columns),None)
            if label and count:
                choices[candidate.relative_to(run.source_path).as_posix()]=(candidate,label,count)
        enrichment={recipe[0]:recipe for recipe in RECIPES.get(run.module,())}
        if not choices and not enrichment:
            return self.status.setText("No supported frozen plot recipe is available for this run.")
        selected,ok=QInputDialog.getItem(self,"Regenerate figures","Frozen table or standard plot recipe",list(enrichment)+list(choices),editable=False)
        if not ok:return
        if selected in enrichment:
            parent=remembered_directory(self,"graph_export","Choose parent folder for new figure exports")
            if parent:
                worker=EnrichmentFigureWorker(self.project,run,enrichment[selected],parent,self)
                self.worker=worker
                self.regenerate.setEnabled(False)
                self.status.setText("Rendering frozen enrichment tables…")
                worker.succeeded.connect(lambda path:self.status.setText(f"Regenerated figures: {path}"))
                worker.failed.connect(lambda error:self.status.setText(f"Figure regeneration failed: {error}"))
                worker.finished.connect(self._regeneration_finished)
                worker.finished.connect(worker.deleteLater)
                worker.start()
            return
        size,ok=QInputDialog.getInt(self,"Regenerate frequency figure","Terms per page",20,1,200)
        if not ok:return
        parent=remembered_directory(self,"graph_export","Choose parent folder for new figure exports")
        if parent:
            source,label,count=choices[selected]
            try:
                path=regenerate_frequency(run,source,parent,label,count,size)
            except (OSError,ValueError,RuntimeError) as error:
                self.status.setText(f"Figure regeneration failed: {error}")
            else:
                self.status.setText(f"Regenerated frequency figures: {path}")
    def _regeneration_finished(self):
        self.worker=None
        self.regenerate.setEnabled(True)

    def is_running(self):return bool(self.worker and self.worker.isRunning())
