from __future__ import annotations
from .compact_controls import ActionBar, CurrentTabWidget
from .dialog_folders import remembered_save
from .analysis_layout import add_history_run, show_run_status
from .protein_selection import ProteinSelection
from .figure_preview import ExpandedFigureView, fullscreen_diagram
from ..core.pathway_resources import kegg_release, supplemental_paths
from .scientific_table import scientific_item, size_scientific_headers
from pathlib import Path
from PySide6.QtCore import Signal,Qt
from PySide6.QtGui import QImage, QPixmap
from PySide6.QtWidgets import QSplitter
import pandas as pd
from PySide6.QtWidgets import QComboBox,QDoubleSpinBox,QFileDialog,QFormLayout,QHBoxLayout,QLabel,QLineEdit,QMessageBox,QProgressBar,QPushButton,QScrollArea,QSpinBox,QTableWidget,QTableWidgetItem,QTabWidget,QVBoxLayout,QWidget
from ..core.database_manager import DatabaseManager
from .analysis_layout import DatabaseDescription, compact_database_details, scrollable_configuration
from ..core.go_analysis import available_sets
from ..core.kegg_analysis import KEGGOutputs,kegg_readiness,read_kegg_outputs
from ..core.project import Project
from ..core.pathway_viewer import render_overlay,export_overlay,pathway_proteins,protein_pathways
from ..core.kegg_analysis import list_kegg_runs
class KEGGPage(QWidget):
 run_requested=Signal(dict);open_database_requested=Signal();export_requested=Signal(str)
 pathway_requested=Signal(str,object)
 def __init__(self,manager:DatabaseManager):
  super().__init__();self.manager=manager;self.project=None;self.outputs=None
  self.database=DatabaseDescription();self.source=QLabel("Source: Local KEGG snapshot");self.open_database=QPushButton("Open Database Manager")
  self.target=QComboBox();self.background=QComboBox();self.policy=QComboBox();self.policy.addItem("Unambiguous mappings only","unique-only");self.policy.addItem("Include all mapped candidates — exploratory","all-candidates")
  self.manual=ProteinSelection();self.fdr=QDoubleSpinBox();self.fdr.setRange(.000001,1);self.fdr.setValue(.05);self.pvalue=QDoubleSpinBox();self.pvalue.setRange(.000001,1);self.pvalue.setValue(1);self.minimum=QSpinBox();self.minimum.setRange(1,10000);self.minimum.setValue(3);self.top=QSpinBox();self.top.setRange(1,200);self.top.setValue(20)
  form=QFormLayout();form.addRow("1. Select protein set",self.target);form.addRow("Manual selection",self.manual);form.addRow("2. Select background",self.background);form.addRow("3. Select mapping policy",self.policy);form.addRow("FDR cutoff",self.fdr);form.addRow("P-value cutoff",self.pvalue);form.addRow("Minimum gene count",self.minimum);form.addRow("Top N",self.top)
  def update_manual():form.setRowVisible(self.manual,any(combo.currentData()=="manual" for combo in (self.target,self.background)))
  self.target.currentIndexChanged.connect(update_manual);self.background.currentIndexChanged.connect(update_manual);update_manual()
  self.help=QLabel("Pathway frequency shows how many genes from the selected protein set belong to each KEGG pathway. Pathway enrichment tests whether a pathway contains more genes from the selected set than expected from the selected background. The background represents the genes that could have been selected in this experiment. FDR controls multiple-testing errors.");self.help.setWordWrap(True)
  self.ready=QLabel();self.run=QPushButton("Run KEGG analysis");self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();config=QWidget();cl=QVBoxLayout(config)
  self._running=False
  self.ready.setText("Open a project to configure KEGG analysis.")
  self.run.setEnabled(False)
  for w in (self.database,self.source,self.open_database):cl.addWidget(w)
  cl.addLayout(form);cl.addWidget(self.help);cl.addWidget(self.ready);cl.addWidget(self.run);cl.addWidget(self.progress)
  self.summary=QTableWidget();self.frequency=QTableWidget();self.enrichment=QTableWidget();self.pathway=QComboBox();self.proteins=QTableWidget()
  self.scale=1.0;self.overlay=None;self._scene_image_key=None
  summary_page=QWidget();summary_layout=QVBoxLayout(summary_page)
  self.enrichment_note=QLabel();self.enrichment_note.setWordWrap(True);self.enrichment_note.hide()
  summary_layout.addWidget(self.enrichment_note);summary_layout.addWidget(self.summary,1)
  self.fit=QPushButton("Fit");self.actual=QPushButton("1:1");self.zoom_in=QPushButton("+");self.zoom_out=QPushButton("−");self.export=QPushButton("Export map…");controls = ActionBar()
  for button,label in ((self.fit,"Fit to Window"),(self.actual,"Actual Size"),
                       (self.zoom_in,"Zoom In"),(self.zoom_out,"Zoom Out")):
   button.setToolTip(label)
   button.setAccessibleName(label)
  for b in (self.fit,self.actual,self.zoom_in,self.zoom_out,self.export):controls.addWidget(b)
  self.scroll=ExpandedFigureView(QPixmap())
  self.scroll.setText("Pathway image unavailable.")
  self.zoom_label=QLabel("100%")
  self.scroll.zoom_changed.connect(self._zoom_changed)
  viewer=QWidget();self.viewer=viewer;vl=QVBoxLayout(viewer)
  viewer.setProperty("hideResultActions", True)
  vl.addWidget(self.pathway);vl.addLayout(controls)
  self.protein_panel=QWidget()
  panel_layout=QVBoxLayout(self.protein_panel)
  panel_layout.setContentsMargins(0,0,0,0)
  self.protein_search=QLineEdit(placeholderText="Filter pathway proteins")
  self.protein_search.textChanged.connect(self._filter_proteins)
  panel_layout.addWidget(self.protein_search)
  panel_layout.addWidget(self.proteins,1)
  split=QSplitter(Qt.Orientation.Horizontal)
  split.addWidget(self.scroll);split.addWidget(self.protein_panel)
  split.setChildrenCollapsible(False)
  split.setStretchFactor(0,3);split.setStretchFactor(1,2)
  self.map_splitter=split
  self.protein_panel.hide()
  self._protein_width=None
  self.toggle_proteins=QPushButton("Show proteins")
  self.toggle_proteins.clicked.connect(self._toggle_protein_panel)
  fullscreen=QPushButton("Full Screen")
  fullscreen.clicked.connect(lambda:fullscreen_diagram(split,self.scroll))
  controls.addWidget(self.zoom_label)
  controls.addWidget(self.toggle_proteins)
  controls.addWidget(fullscreen)
  self.resource_status=QLabel();self.resource_status.setWordWrap(True);vl.addWidget(self.resource_status)
  vl.addWidget(split,1)
  open_explorer=QPushButton("Pathway Explorer")
  open_explorer.setToolTip("Open in Pathway Explorer")
  open_explorer.clicked.connect(self._open_pathway_explorer)
  controls.addWidget(open_explorer)
  manage_resources=QPushButton("Resources")
  manage_resources.setToolTip("Manage pathway resources")
  manage_resources.clicked.connect(self.open_database_requested)
  controls.addWidget(manage_resources)
  self.export.setEnabled(False)
  for table in (self.frequency,self.enrichment):
   table.cellDoubleClicked.connect(lambda row,_column,t=table:self._activate_pathway_row(t,row))
  self.protein=QComboBox();self.protein_paths=QTableWidget();self.open_path=QPushButton("Open in Pathway Viewer");protein_view=QWidget();pl=QVBoxLayout(protein_view);pl.addWidget(QLabel("Select protein/gene"));pl.addWidget(self.protein);pl.addWidget(self.protein_paths);pl.addWidget(self.open_path)
  self.history=QComboBox();history=QWidget();hl=QVBoxLayout(history);hl.addWidget(QLabel("Previous KEGG runs"));hl.addWidget(self.history);self.history_status=QLabel();hl.addWidget(self.history_status);hl.addStretch()
  compact_database_details(config.layout(), self.database, self.open_database, "KEGG")
  tabs=CurrentTabWidget();self.tabs=tabs;tabs.addTab(scrollable_configuration(config, self.run),"Configuration");tabs.addTab(summary_page,"Summary");tabs.addTab(self.frequency,"Pathway Frequency");tabs.addTab(self.enrichment,"Pathway Enrichment");tabs.addTab(viewer,"Pathway Viewer");tabs.addTab(protein_view,"Proteins");tabs.addTab(history,"History");layout=QVBoxLayout(self);layout.addWidget(tabs)
  self.run.clicked.connect(self._emit);self.open_database.clicked.connect(self.open_database_requested);self.pathway.currentIndexChanged.connect(self._show_pathway);self.fit.clicked.connect(self.fit_to_window);self.actual.clicked.connect(lambda:self._set_scale(1));self.zoom_in.clicked.connect(lambda:self._set_scale(self.scale*1.25));self.zoom_out.clicked.connect(lambda:self._set_scale(self.scale/1.25));self.export.clicked.connect(self._export);self.protein.currentIndexChanged.connect(self._show_protein_paths);self.open_path.clicked.connect(self._open_selected_path)
  self.history.currentIndexChanged.connect(lambda _:self._load_history(self.history.currentData()))
 def set_project(self,project:Project|None):
  self.project=project;self.target.clear();self.background.clear()
  self.outputs=None
  self.enrichment_note.hide()
  self.history.blockSignals(True);self.history.clear()
  self.pathway.clear();self.protein.clear();self.overlay=None
  self.export.setEnabled(False)
  for table in (self.summary,self.frequency,self.enrichment,self.proteins,self.protein_paths):
   table.setRowCount(0)
  self.manual.load_catalog(project)
  if project:
   for key,label in available_sets(project).items():self.target.addItem(label,key);self.background.addItem(label,key)
   i=self.background.findData("mapped");self.background.setCurrentIndex(max(i,0))
   self.background.insertItem(0,"All KEGG-mapped genes in the experiment","all_experiment");self.background.setCurrentIndex(0)
   for run_id in list_kegg_runs(project):
    add_history_run(self.history,run_id,project.root/"analyses/KEGG/runs"/run_id/"metadata.json",
                    "KEGG",target_key="target",background_key="background",method_key="enrichment_method")
  self.history.setCurrentIndex(-1);self.history.blockSignals(False)
  state=kegg_readiness(project,self.manager);ok,msg=self.manager.pathway_analysis_compatibility();snap=self.manager.active_snapshot();self.database.setText(f"KEGG database\nStatus: {msg}\nSnapshot: {snap.name if snap else '—'}")
  self.ready.setText("Running KEGG analysis…" if self._running else state.reason)
  self.run.setEnabled(state.ready and not self._running)
 def _emit(self):
  rows=self.manual.source_rows()
  self.run_requested.emit({"target_selection":self.target.currentData(),"background_selection":self.background.currentData(),"manual_rows":rows,"mapping_policy":self.policy.currentData(),"fdr_cutoff":self.fdr.value(),"p_cutoff":self.pvalue.value(),"min_count":self.minimum.value(),"top_n":self.top.value()})
 def set_running(self,running):
  self._running=running
  state=kegg_readiness(self.project,self.manager)
  self.progress.setVisible(running)
  self.ready.setText("Running KEGG analysis…" if running else state.reason)
  self.run.setEnabled(not running and state.ready)
 def _fill(self,table,frame):
  table.setRowCount(len(frame));table.setColumnCount(len(frame.columns));table.setHorizontalHeaderLabels(list(frame.columns))
  for r,row in enumerate(frame.itertuples(index=False,name=None)):
   for c,v in enumerate(row):table.setItem(r,c,scientific_item(v,frame.columns[c]))
  size_scientific_headers(table)
  if table in (self.frequency,self.enrichment) and "name" in frame:
   column=frame.columns.get_loc("name")
   table.horizontalHeader().moveSection(table.horizontalHeader().visualIndex(column),0)
   table.setColumnWidth(column,max(280,table.columnWidth(column)))
 def show_outputs(self,o:KEGGOutputs):
  show_run_status(self.history_status,"KEGG",o.root,o.metadata)
  note=o.metadata.get("enrichment_note") or ""
  self.enrichment_note.setText(note)
  self.enrichment_note.setVisible(bool(note))
  summary=o.summary.copy()
  if "metric" in summary:
   summary["metric"]=summary["metric"].replace({
    "Entities mapped to KEGG":"KEGG mapping rows with candidates",
    "Entities ambiguous":"Ambiguous KEGG mapping rows",
   })
  self.outputs=o;self._fill(self.summary,summary);self._fill(self.frequency,o.frequency);self._fill(self.enrichment,o.enrichment);self.pathway.clear()
  pathways=pd.concat([o.frequency,o.enrichment],ignore_index=True).drop_duplicates("pathway_id")
  for row in pathways.itertuples():self.pathway.addItem(f"{row.pathway_id} — {getattr(row,'name','')}",row.pathway_id)
  self.protein.clear()
  for row in o.mapping[o.mapping.included_in_analysis.astype(bool)].itertuples():self.protein.addItem(f"{row.gene_symbol} — {row.kegg_gene_id}",str(row.kegg_gene_id))
 def _show_pathway(self):
  pid=self.pathway.currentData();snap=self.manager.active_snapshot()
  self.overlay=None;self._scene_image_key=None;self.export.setEnabled(False);self.proteins.setRowCount(0)
  self.scroll.setText("Pathway image unavailable.")
  self.resource_status.clear()
  if not pid:return
  recorded=self.outputs.metadata.get("snapshot_id") if self.outputs else None
  if recorded and (not snap or snap.name!=recorded):
   root=getattr(self.manager,"snapshots_root",None)
   snap=(root/recorded if root is not None and isinstance(recorded,str)
         and recorded not in {".",".."} and all(char not in recorded for char in "/\\:") else None)
  image=snap/"images"/f"{pid}.png" if snap else None
  if snap and not image.is_file() and (release:=kegg_release(snap)):
   image=supplemental_paths(snap,pid,release).get("image.png",image)
  self.resource_status.setText("Official pathway image unavailable in the run's local KEGG snapshot.")
  if image and image.is_file():
   original=QImage(str(image))
   if not original.isNull():
    self.overlay=original;self.fit_to_window()
    self.resource_status.setText("Official image available. No matching frozen KGML coordinates are available for highlighting.")
   nodes_path=self.outputs.root/"pathways/pathway_nodes.csv" if self.outputs else None
   if nodes_path and nodes_path.is_file():
    try:
     nodes=pd.read_csv(nodes_path);hits=nodes[nodes["pathway_id"]==pid]
     if not hits.empty:
      self.overlay=render_overlay(image,hits);self.fit_to_window();self.export.setEnabled(True)
      self.resource_status.setText("Official image with experimental highlights from this run.")
    except (OSError,ValueError,KeyError) as error:self.resource_status.setText(f"Could not load frozen pathway coordinates: {error}")
  if self.outputs:
   membership_path=self.outputs.root/"mapping/pathway_membership.csv"
   if membership_path.is_file():
    members=pd.read_csv(membership_path);members=members[members["pathway_id"]==pid]
    wanted=[x for x in ("gene_symbol","kegg_gene_id","uniprot_accession","protein_name","original_id","uniprot_function","ncbi_summary") if x in members.columns];self._fill(self.proteins,members[wanted])
    self._filter_proteins(self.protein_search.text())
 def _toggle_protein_panel(self):
  show=self.protein_panel.isHidden()
  if not show:
   self._protein_width=self.map_splitter.sizes()[1]
  self.protein_panel.setVisible(show)
  self.toggle_proteins.setText("Hide proteins" if show else "Show proteins")
  self.viewer.setProperty("hideResultActions", not show)
  if refresh:=getattr(self,"_refresh_result_actions",None):
   refresh(self.tabs.currentIndex())
  if show:
   total=self.map_splitter.width()
   width=min(self._protein_width or total//3,total*2//3)
   self.map_splitter.setSizes([total-width,width])
 def _filter_proteins(self,query):
  needle=query.casefold().strip()
  for row in range(self.proteins.rowCount()):
   matches=not needle or any(needle in self.proteins.item(row,col).text().casefold()
                              for col in range(self.proteins.columnCount()))
   self.proteins.setRowHidden(row,not matches)
 def _zoom_changed(self,scale):
  self.scale=scale
  self.zoom_label.setText(f"{scale:.0%}")
 def _sync_map(self):
  if self.overlay is not None and self.overlay.cacheKey()!=self._scene_image_key:
   self.scroll.setPixmap(QPixmap.fromImage(self.overlay))
   self._scene_image_key=self.overlay.cacheKey()
 def _set_scale(self,value):
  if self.overlay is not None:
   self._sync_map()
   level=max(.1,min(8.0,float(value)))
   self.scroll.zoom(level/self.scroll.transform().m11())
 def fit_to_window(self):
  if self.overlay is not None:
   self._sync_map()
   self.scroll.fit()
 def _export(self):
  if self.overlay is None:return
  pid=self.pathway.currentData();internal=self.project.root/"analyses/KEGG/pathways"/pid/"highlighted.png";export_overlay(self.overlay,internal);name,_=remembered_save(self,"graph_export","Export Highlighted Pathway",f"{pid}_highlighted.png","PNG (*.png)")
  if name:
   try:export_overlay(self.overlay,Path(name))
   except OSError as e:QMessageBox.warning(self,"Export failed",str(e))
 def _show_protein_paths(self):
  if not self.project or not self.protein.currentData():return
  p=self.outputs.root/"mapping/pathway_membership.csv" if self.outputs else Path()
  if p.is_file():self._fill(self.protein_paths,protein_pathways(pd.read_csv(p),self.protein.currentData()))
 def _open_selected_path(self):
  row=self.protein_paths.currentRow()
  if row>=0:
   pid=self.protein_paths.item(row,0).text();i=self.pathway.findData(pid)
   if i>=0:self.pathway.setCurrentIndex(i);self.tabs.setCurrentWidget(self.viewer)
 def _activate_pathway_row(self,table,row):
  for column in range(table.columnCount()):
   header=table.horizontalHeaderItem(column)
   if header and header.text().replace(" ","_").lower()=="pathway_id":
    item=table.item(row,column)
    if item:
     index=self.pathway.findData(item.text())
     if index>=0:
      self.pathway.setCurrentIndex(index);self.tabs.setCurrentWidget(self.viewer);self.fit_to_window()
    return
 def _open_pathway_explorer(self):
  pathway_id=self.pathway.currentData()
  if self.outputs and pathway_id:
   self.pathway_requested.emit(str(pathway_id),self.outputs.metadata)
 def _load_history(self,run_id):
  if not self.project or not run_id:return
  try:self.show_outputs(read_kegg_outputs(self.project,run_id))
  except RuntimeError as error:self.ready.setText(f"Historical run is incomplete: {error}")
