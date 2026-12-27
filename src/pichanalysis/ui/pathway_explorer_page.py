"""Project-scoped, local-only multi-source Pathway Explorer."""
from __future__ import annotations
from .compact_controls import ActionBar
from .figure_preview import fullscreen_diagram
from .dialog_folders import remembered_save
from .scientific_table import scientific_item, size_scientific_headers
from pathlib import Path

import pandas as pd

from PySide6.QtCore import Qt, QThread, Signal, QRectF, QPointF
from PySide6.QtGui import QColor, QBrush, QPen, QPixmap, QPainterPath, QPolygonF, QPainter, QImage, QPdfWriter
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import (QApplication, QComboBox, QFormLayout, QGraphicsItem,
    QGraphicsPixmapItem, QGraphicsRectItem, QGraphicsPathItem, QGraphicsSimpleTextItem, QGraphicsScene, QGraphicsView, QHBoxLayout,
    QAbstractItemView, QCheckBox, QFileDialog, QLabel, QLineEdit, QMessageBox, QPushButton, QSlider, QSplitter, QTabWidget, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget)

from ..core.pathway_explorer import (KEGGPathwayRepository, ReactomePathwayRepository, PathwayModel, PathwayRef,
    load_navigation_state, save_navigation_state)
from ..core.pathway_overlays import LAYER_TYPES, OverlaySource, build_layer, discover_frozen_tables, load_frozen_table, suggested_fields
from ..core.pathway_resources import acquire_pathway_resources


class PathwayLoadWorker(QThread):
    loaded = Signal(object, str)
    failed = Signal(str, str)
    def __init__(self, repository, pathway_id, token, parent=None, *, acquire=None):
        super().__init__(parent); self.repository=repository; self.pathway_id=pathway_id; self.token=token
        self.acquire=acquire
    def run(self):
        try:
            if self.acquire:
                acquire_pathway_resources(self.repository,self.acquire)
            self.loaded.emit(self.repository.load(self.pathway_id),self.token)
        except Exception as error:self.failed.emit(str(error),self.token)


class PathwayGraphicsView(QGraphicsView):
    element_selected = Signal(str)
    def __init__(self):
        super().__init__();self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag);self.setRenderHints(self.renderHints())
        self._scene=QGraphicsScene(self);self.setScene(self._scene);self._rectangles={};self._model=None;self._overlay_items=[]
        self._fitting = True
    def show_model(self,model:PathwayModel):
        self._scene.clear();self._rectangles={};self._overlay_items=[];self._model=model
        native=model.reference.source=="Reactome" and bool(model.provenance.get("interactive_resources"))
        if model.image_path and model.image_path.is_file() and not native:
            pixmap=QPixmap(str(model.image_path));self._scene.addItem(QGraphicsPixmapItem(pixmap));self._scene.setSceneRect(pixmap.rect())
        for graphic in model.graphics if model.provenance.get("image_structure_compatible",True) else []:
            if None in (graphic.x,graphic.y,graphic.width,graphic.height):continue
            raw=graphic.attributes;left=graphic.x-graphic.width/2;top=graphic.y-graphic.height/2;rect=QRectF(left,top,graphic.width,graphic.height);path=QPainterPath();renderable=str(raw.get("renderableClass","")).casefold()
            if graphic.graphic_type=="edge":
                for segment in raw.get("segments",[]):
                    start,end=segment.get("from",{}),segment.get("to",{});path.moveTo(float(start.get("x",0)),float(start.get("y",0)));path.lineTo(float(end.get("x",0)),float(end.get("y",0)))
            elif renderable in {"chemical","chemicaldrug"}:path.addEllipse(rect)
            elif renderable=="complex":
                cut=min(7.0,graphic.height/3);path.addPolygon(QPolygonF([QPointF(left+cut,top),QPointF(left+graphic.width-cut,top),QPointF(left+graphic.width,top+cut),QPointF(left+graphic.width,top+graphic.height-cut),QPointF(left+graphic.width-cut,top+graphic.height),QPointF(left+cut,top+graphic.height),QPointF(left,top+graphic.height-cut),QPointF(left,top+cut)]));path.closeSubpath()
            elif renderable in {"entityset","processnode","encapsulatednode","compartment"}:path.addRoundedRect(rect,6,6)
            else:path.addRect(rect)
            item=QGraphicsPathItem(path);item.setData(0,graphic.graphic_id);item.setPen(QPen(QColor("#B45309") if graphic.graphic_type=="compartment" else QColor("#374151"),1));item.setBrush(QBrush(QColor(250,240,240,80) if graphic.graphic_type=="compartment" else QColor(219,234,254,180) if graphic.graphic_type=="node" else Qt.BrushStyle.NoBrush))
            item.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsSelectable);self._scene.addItem(item);self._rectangles[graphic.graphic_id]=item
            if graphic.label and graphic.graphic_type in {"node","compartment"}:
                text=QGraphicsSimpleTextItem(graphic.label);text.setPos(left+3,top+2);text.setZValue(item.zValue()+1);self._scene.addItem(text)
        if native:
            min_x,min_y,max_x,max_y=(model.provenance.get("native_bounds") or (0,0,0,0));self._scene.setSceneRect(QRectF(min_x,min_y,max_x-min_x,max_y-min_y))
        self.fit()
    def mouseReleaseEvent(self,event):
        super().mouseReleaseEvent(event)
        selected=self._scene.selectedItems()
        if selected and selected[0].data(0):self.element_selected.emit(str(selected[0].data(0)))
    def select_graphic(self,graphic_id):
        for key,item in self._rectangles.items():
            item.setSelected(key==graphic_id);item.setPen(QPen(QColor("#ff1744") if key==graphic_id else QColor(0,0,0,0),3))
        item=self._rectangles.get(graphic_id)
        if item:self.centerOn(item)
    def zoom(self,factor):
        self._fitting = False
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.scale(factor,factor)
    def fit(self):
        self._fitting = True
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        if not self._scene.sceneRect().isEmpty():self.fitInView(self._scene.sceneRect(),Qt.AspectRatioMode.KeepAspectRatio)
    def reset_view(self):
        self.zoom(1)
        self.resetTransform()
    def resizeEvent(self,event):
        super().resizeEvent(event)
        if self._fitting:
            self.fit()
    def clear_overlay(self):
        for item in self._overlay_items:self._scene.removeItem(item)
        self._overlay_items=[]
    @staticmethod
    def _state_color(state,layer):
        status=str(state.get("status","")).casefold();classification=str(state.get("classification","")).casefold()
        if "no information" in status:return QColor("#B8B8B8")
        if "not tested" in status:return QColor("#FFFFFF")
        if "mixed" in status:return QColor("#F59E0B")
        if layer.legend.get("kind")=="diverging" and state.get("value") is not None:
            limit=float(layer.legend.get("limit") or 1);ratio=max(-1,min(1,float(state["value"])/limit))
            return QColor.fromRgbF(1,1-ratio,1-ratio) if ratio>=0 else QColor.fromRgbF(1+ratio,1+ratio,1)
        if any(word in classification for word in ("absent","not detected")):return QColor("#D1D5DB")
        if any(word in classification for word in ("increase","up","first","exclusive")):return QColor("#DC2626")
        if any(word in classification for word in ("decrease","down","second")):return QColor("#2563EB")
        return QColor("#16A34A")
    def apply_layers(self,layers,opacity=.65,enabled=True):
        self.clear_overlay()
        if not enabled:return
        for graphic in self._model.graphics:
            base=self._rectangles.get(graphic.graphic_id)
            if not base or not graphic.entity_ids:continue
            states=[]
            for layer in layers:
                states.extend((layer,state) for entity_id in graphic.entity_ids if (state:=layer.entity_states.get(entity_id)) and state.get("status")!="No information available")
            if not states:continue
            rect=base.boundingRect();count=len(states)
            for index,(layer,state) in enumerate(states):
                marker=layer.layer_type in {"Mitochondrial Evidence","mtDNA Evidence"}
                segment=QGraphicsRectItem(rect.right()-7-index*7,rect.top()-3,7,7,base) if marker else QGraphicsRectItem(rect.left()+rect.width()*index/count,rect.top(),rect.width()/count,rect.height(),base)
                color=self._state_color(state,layer);color.setAlphaF(max(0,min(1,float(opacity))));segment.setBrush(QBrush(color));segment.setPen(QPen(Qt.PenStyle.NoPen));segment.setToolTip(f"{layer.layer_type}: {state.get('status')}\n{state.get('classification','')}");self._overlay_items.append(segment)
    def export_graphic(self,path):
        path=str(path);rect=self._scene.sceneRect();suffix=Path(path).suffix.lower()
        if suffix==".svg":
            if self._model.image_path and not self._model.provenance.get("interactive_resources"):raise ValueError("SVG is unavailable because this pathway uses a raster source image.")
            generator=QSvgGenerator();generator.setFileName(path);generator.setSize(rect.size().toSize());generator.setViewBox(rect.toRect());device=generator
        elif suffix==".pdf":device=QPdfWriter(path)
        else:
            image=QImage(max(1,int(rect.width()*2)),max(1,int(rect.height()*2)),QImage.Format.Format_ARGB32);image.fill(Qt.GlobalColor.white);device=image
        painter=QPainter(device);self._scene.render(painter);painter.end()
        if suffix not in {".pdf",".svg"}:device.save(path)


class PathwayCard(QWidget):
    def __init__(self,model:PathwayModel,pathway_opener=None,protein_opener=None,parent=None):
        super().__init__(parent);self.model=model
        layout=QVBoxLayout(self);heading=QLabel(f"<h2>{model.title}</h2><p>{model.reference.pathway_id} · {model.reference.organism_code or 'Reference map'} · snapshot {model.reference.snapshot_id}</p>")
        heading.setWordWrap(True);layout.addWidget(heading)
        controls=ActionBar();self.zoom_in=QPushButton("Zoom In");self.zoom_out=QPushButton("Zoom Out");self.fit=QPushButton("Fit to View");self.reset=QPushButton("Actual Size");self.overlay_enabled=QCheckBox("Experimental overlay");self.overlay_enabled.setChecked(True);self.opacity=QSlider(Qt.Orientation.Horizontal);self.opacity.setRange(10,100);self.opacity.setValue(65);self.export_overlay_button=QPushButton("Export overlay…");self.legend=QLabel("No experimental overlay")
        self.mode=QComboBox();self.mode.addItems(["Split-node comparison","Side-by-side comparison"])
        for button in (self.zoom_in,self.zoom_out,self.fit,self.reset,self.mode,self.overlay_enabled,self.opacity,self.export_overlay_button):controls.addWidget(button)
        layout.addLayout(controls);layout.addWidget(self.legend)
        splitter=QSplitter();self.diagram_panel=QSplitter();self.view=PathwayGraphicsView();self.comparison_view=PathwayGraphicsView();self.diagram_panel.addWidget(self.view);self.diagram_panel.addWidget(self.comparison_view);self.comparison_view.hide();splitter.addWidget(self.diagram_panel)
        panels=QTabWidget();self.info=QLabel();self.info.setWordWrap(True);self.component_page=QWidget();component_layout=QVBoxLayout(self.component_page);self.component_filter=QLineEdit();self.component_filter.setPlaceholderText("Filter documented components");self.open_protein=QPushButton("Open selected protein in Protein Explorer");self.components=QTableWidget();self.components.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection);component_layout.addWidget(self.component_filter);component_layout.addWidget(self.open_protein);component_layout.addWidget(self.components);self.details=QLabel("Select a component or graphical element.");self.details.setWordWrap(True);self.relations=QTableWidget();self.reactions=QTableWidget();self.hierarchy=QTableWidget()
        panels.addTab(self.info,"Pathway Information");panels.addTab(self.component_page,"Components");panels.addTab(self.hierarchy,"Hierarchy");panels.addTab(self.relations,"Relations");panels.addTab(self.reactions,"Reactions");panels.addTab(self.details,"Selected Entity");splitter.addWidget(panels);splitter.setStretchFactor(0,3);splitter.setStretchFactor(1,2);layout.addWidget(splitter,1)
        show_details = QPushButton("Hide details")
        show_details.setCheckable(True)
        show_details.setChecked(True)
        show_details.toggled.connect(panels.setVisible)
        show_details.toggled.connect(lambda visible:show_details.setText("Hide details" if visible else "Show details"))
        controls.addWidget(show_details)
        fullscreen = QPushButton("Full Screen")
        fullscreen.clicked.connect(lambda:fullscreen_diagram(splitter,self.diagram_panel,
                                   fit=self._fit_diagrams,actual=self._reset_diagrams))
        controls.addWidget(fullscreen)
        self.view.show_model(model);self._populate();self.zoom_in.clicked.connect(lambda:self.view.zoom(1.25));self.zoom_out.clicked.connect(lambda:self.view.zoom(.8));self.fit.clicked.connect(self._fit_diagrams);self.reset.clicked.connect(self._reset_diagrams)
        self.view.element_selected.connect(self.select_graphic);self.components.cellClicked.connect(self.select_component);self.component_filter.textChanged.connect(self.filter_components)
        if pathway_opener:self.hierarchy.cellDoubleClicked.connect(lambda row,_:pathway_opener(PathwayRef(model.reference.source,self.hierarchy.item(row,1).text(),model.reference.organism_code,model.reference.tax_id,model.reference.snapshot_id,model.reference.project_context,model.reference.experimental_context)))
        if protein_opener:self.open_protein.clicked.connect(lambda:protein_opener(self.model,self.components.item(self.components.currentRow(),0).data(Qt.ItemDataRole.UserRole)) if self.components.currentRow()>=0 else None)
        else:self.open_protein.setEnabled(False)
        self.layers=[];self.overlay_enabled.toggled.connect(self._apply_layers);self.opacity.valueChanged.connect(self._apply_layers);self.mode.currentIndexChanged.connect(self._apply_layers);self.export_overlay_button.clicked.connect(self._export_overlay)

    def _fit_diagrams(self):
        self.view.fit()
        if self.comparison_view.isVisible():
            self.comparison_view.fit()

    def _reset_diagrams(self):
        self.view.reset_view()
        if self.comparison_view.isVisible():
            self.comparison_view.reset_view()

    def set_layers(self,layers):
        self.layers=list(layers)
        if len(self.layers)==2 and all(item.legend.get("kind")=="diverging" for item in self.layers) and self.layers[0].context.get("scale")==self.layers[1].context.get("scale"):
            limit=max(float(item.legend.get("limit") or 0) for item in self.layers)
            for item in self.layers:item.legend["limit"]=limit
        descriptions=[]
        for item in self.layers:
            descriptions.append(f"{item.layer_type}: zero-centered ±{item.legend.get('limit')}" if item.legend.get("kind")=="diverging" else f"{item.layer_type}: categorical; gray = no information, white = not tested, amber = mixed")
        if any(item.layer_type in {"Mitochondrial Evidence","mtDNA Evidence"} for item in self.layers):descriptions.append("Independent corner markers denote mitochondrial/mtDNA evidence; they do not change experimental colors.")
        self.legend.setText(" | ".join(descriptions) or "No experimental overlay");self._apply_layers()
    def _apply_layers(self):
        side=self.mode.currentIndex()==1 and len(self.layers)>=2;self.comparison_view.setVisible(side)
        if side:
            self.comparison_view.show_model(self.model);self.view.apply_layers(self.layers[:1],self.opacity.value()/100,self.overlay_enabled.isChecked());self.comparison_view.apply_layers(self.layers[1:2],self.opacity.value()/100,self.overlay_enabled.isChecked())
        else:self.view.apply_layers(self.layers,self.opacity.value()/100,self.overlay_enabled.isChecked())
    def _export_overlay(self):
        vector=";;SVG vector image (*.svg)" if not self.model.image_path or self.model.provenance.get("interactive_resources") else ""
        path,_=remembered_save(self,"graph_export","Export pathway overlay","","PNG image (*.png);;PDF document (*.pdf)"+vector)
        if path:
            self.view.export_graphic(path)
            if self.comparison_view.isVisible():self.comparison_view.export_graphic(str(Path(path).with_name(Path(path).stem+"_B"+Path(path).suffix)))
            Path(path).with_name(Path(path).stem+"_legend.txt").write_text(self.legend.text()+"\n",encoding="utf-8")
    def _populate(self):
        p=self.model.provenance;limits="<br>".join(self.model.limitations) or "None recorded"
        self.info.setText(f"<b>Source:</b> {self.model.reference.source}<br><b>Version:</b> {p.get('version','Unknown')}<br><b>Snapshot:</b> {self.model.reference.snapshot_id}<br><b>Taxonomy ID:</b> {self.model.reference.tax_id or 'Unknown'}<br><b>Summary:</b> {p.get('summary') or 'Unavailable'}<br><b>Structure:</b> {'Available' if self.model.kgml_path or self.model.relations or self.model.reactions else 'Unavailable'}<br><b>Official diagram:</b> {'Available' if self.model.image_path else 'Unavailable'}<br><b>License:</b> {p.get('license','Unknown')}<br><b>Limitations:</b> {limits}")
        occurrences={entity.entity_id:[graphic.graphic_id for graphic in self.model.entity_occurrences(entity.entity_id)] for entity in self.model.entities}
        headers=("Original identifier","Name","Stable ID","Entity type","Organism","Reference identifier","UniProt accession","Isoform","Evidence","Compartment","Modifications","Complex participation","Set participation","Reaction participation","Mapped identifiers","Graphical elements","Documented relations","Source","Provenance","Identity resolution");self.components.setColumnCount(len(headers));self.components.setHorizontalHeaderLabels(headers);self.components.setRowCount(len(self.model.entities))
        for row,entity in enumerate(self.model.entities):
            entry_ids={graphic.entry_id for graphic in self.model.entity_occurrences(entity.entity_id)}
            related=[f"{relation.entry1}-{relation.entry2}:{relation.relation_type}" for relation in self.model.relations if relation.entry1 in entry_ids or relation.entry2 in entry_ids]
            attr=entity.attributes;values=(entity.original_identifier,entity.name,attr.get("stable_id",""),entity.entity_type,entity.organism_code,attr.get("reference_identifier",""),attr.get("uniprot_accession",""),attr.get("isoform",""),attr.get("evidence",""),attr.get("compartment",""),attr.get("modifications",""),attr.get("complexes",""),attr.get("sets",""),attr.get("reactions",""),"; ".join(entity.mapped_identifiers),"; ".join(occurrences[entity.entity_id]),"; ".join(related),self.model.reference.source,attr.get("provenance_file",""),entity.resolution_state)
            for column,value in enumerate(values):self.components.setItem(row,column,QTableWidgetItem(value))
            self.components.item(row,0).setData(Qt.ItemDataRole.UserRole,entity.entity_id)
        self.components.setSortingEnabled(True)
        self._fill_table(self.relations,("Entry 1","Entry 2","Type","Subtypes"),[(item.entry1,item.entry2,item.relation_type,"; ".join(f"{name}:{value}" for name,value in item.subtypes)) for item in self.model.relations])
        self._fill_table(self.reactions,("Reaction","Entry","Type","Substrates","Products"),[(item.reaction_id,item.entry_id,item.reaction_type,"; ".join(item.substrates),"; ".join(item.products)) for item in self.model.reactions])
        self._fill_table(self.hierarchy,("Relationship","Stable ID","Name"),[(item.get("relationship",""),item.get("stable_id",""),item.get("name","")) for item in self.model.hierarchy])
    @staticmethod
    def _fill_table(table,headers,rows):
        table.setColumnCount(len(headers));table.setHorizontalHeaderLabels(headers);table.setRowCount(len(rows))
        for row,values in enumerate(rows):
            for column,value in enumerate(values):table.setItem(row,column,QTableWidgetItem(str(value)))
    def filter_components(self,text):
        wanted=text.casefold().strip()
        for row in range(self.components.rowCount()):
            self.components.setRowHidden(row,bool(wanted) and not any(wanted in (self.components.item(row,column).text().casefold() if self.components.item(row,column) else "") for column in range(self.components.columnCount())))
    def select_graphic(self,graphic_id):
        self.view.select_graphic(graphic_id);graphic=next((item for item in self.model.graphics if item.graphic_id==graphic_id),None)
        if not graphic:return
        entity_ids=set(graphic.entity_ids);matches=[]
        for row in range(self.components.rowCount()):
            item=self.components.item(row,0)
            if item and item.data(Qt.ItemDataRole.UserRole) in entity_ids:matches.append(row)
        self.components.clearSelection()
        for row in matches:self.components.selectRow(row)
        entities=[entity for entity in self.model.entities if entity.entity_id in entity_ids]
        self.details.setText(f"<b>Graphical element:</b> {graphic.graphic_id}<br><b>Entry:</b> {graphic.entry_id}<br><b>Graphic type:</b> {graphic.graphic_type or 'Unavailable'}<br><b>Label:</b> {graphic.label or 'Unavailable'}<br><b>Entities:</b> {'; '.join(entity.original_identifier for entity in entities) or 'No biological entity identifier'}")
    def select_component(self,row,_column):
        item=self.components.item(row,0)
        if not item:return
        entity_id=item.data(Qt.ItemDataRole.UserRole);occurrences=self.model.entity_occurrences(entity_id)
        entity=next((value for value in self.model.entities if value.entity_id==entity_id),None)
        if occurrences:self.view.select_graphic(occurrences[0].graphic_id)
        if entity:self.details.setText(f"<b>Identifier:</b> {entity.original_identifier}<br><b>Type:</b> {entity.entity_type}<br><b>Organism:</b> {entity.organism_code or 'Unavailable'}<br><b>Occurrences:</b> {'; '.join(item.graphic_id for item in occurrences) or 'No graphical occurrence'}<br><b>Resolution:</b> {entity.resolution_state}")


class PathwayExplorerPage(QWidget):
    database_manager_requested=Signal()
    protein_requested=Signal(object)
    def __init__(self,database_manager,parent=None):
        super().__init__(parent);self.manager=database_manager;self.project=None;self.repository=None;self.repositories={};self._workers={};self._cards={};self._refs={};self._history=[];self._history_index=-1;self._restoring=False;self._requested_key=""
        layout=QVBoxLayout(self);bar=ActionBar();self.back=QPushButton("Back");self.forward=QPushButton("Forward");self.query=QLineEdit();self.query.setPlaceholderText("Pathway identifier, name, category, gene or protein");self.source=QComboBox();self.source.addItem("All Sources","");self.source.addItem("KEGG","KEGG");self.source.addItem("Reactome","Reactome");self.organism=QComboBox();self.category=QLineEdit();self.category.setPlaceholderText("Category or parent pathway filter");self.exact=QComboBox();self.exact.addItem("Exact and partial matches",False);self.exact.addItem("Exact matches",True);self.search_button=QPushButton("Search");self.open_button=QPushButton("Open Selected Pathway")
        for widget in (self.back,self.forward,self.query,self.source,self.organism,self.category,self.exact,self.search_button,self.open_button):bar.addWidget(widget)
        layout.addLayout(bar);overlay=ActionBar();self.layer_type=QComboBox();self.layer_type.addItems(LAYER_TYPES);self.overlay_table=QComboBox();self.overlay_apply=QPushButton("Apply frozen overlay");self.overlay_clear=QPushButton("Clear overlays");self.overlay_context=QLabel("Select a frozen result table.");self.overlay_context.setWordWrap(True)
        for widget in (QLabel("Overlay"),self.layer_type,self.overlay_table,self.overlay_apply,self.overlay_clear,self.overlay_context):overlay.addWidget(widget)
        layout.addLayout(overlay);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.results=QTableWidget()
        self.cards=QTabWidget();self.cards.setTabsClosable(True)
        splitter=QSplitter(Qt.Orientation.Vertical)
        splitter.addWidget(self.results);splitter.addWidget(self.cards)
        splitter.setStretchFactor(0,1);splitter.setStretchFactor(1,4)
        layout.addWidget(splitter,1)
        tools=ActionBar()
        acquire=QPushButton("Acquire missing resources for this pathway…")
        acquire.clicked.connect(self._acquire_selected)
        expand=QPushButton("Expand diagram area")
        expand.setCheckable(True)
        expand.toggled.connect(lambda checked:self.results.setVisible(not checked))
        tools.addWidget(acquire)
        tools.addWidget(expand)
        tools.addStretch()
        layout.addLayout(tools)
        self.search_button.clicked.connect(self.search);self.query.returnPressed.connect(self.search);self.open_button.clicked.connect(self._open_selected);self.results.cellDoubleClicked.connect(lambda *_:self._open_selected());self.cards.tabCloseRequested.connect(self._close_tab);self.cards.currentChanged.connect(lambda *_:self._persist());self.back.clicked.connect(lambda:self._move(-1));self.forward.clicked.connect(lambda:self._move(1));self.layer_type.currentTextChanged.connect(self._refresh_overlay_tables);self.overlay_apply.clicked.connect(self._apply_selected_overlay);self.overlay_clear.clicked.connect(self._clear_overlays);self._update_navigation()
    def set_project(self,project):
        self._restoring=True;self.project=project;self.repositories={"KEGG":KEGGPathwayRepository(self.manager)}
        if hasattr(self.manager,"reactome"):self.repositories["Reactome"]=ReactomePathwayRepository(self.manager)
        self.repository=self.repositories["KEGG"];self._cards.clear();self._refs.clear();self.cards.clear();self.results.clear();self.organism.clear();self.organism.addItem("All organisms","")
        catalogs=[repository.catalog() for repository in self.repositories.values()];catalog=pd.concat([item for item in catalogs if not item.empty],ignore_index=True,sort=False) if any(not item.empty for item in catalogs) else pd.DataFrame()
        for value in sorted(catalog.organism_code.unique()) if not catalog.empty else []:self.organism.addItem(value,value)
        self.status.setText(self.repository.state);state=load_navigation_state(project) if project else {};self._requested_key=str(state.get("selected_key",""));self._history=[PathwayRef(**item) for item in state.get("history",[])];self._history_index=min(int(state.get("history_index",len(self._history)-1)),len(self._history)-1)
        for item in state.get("open_tabs",[]):self.open_reference(PathwayRef(**item),record_history=False)
        self._restoring=False;self.search();self._refresh_overlay_tables();self._update_navigation()
    def _refresh_overlay_tables(self):
        self.overlay_table.clear()
        if not self.project:return
        for item in discover_frozen_tables(self.project,self.layer_type.currentText()):self.overlay_table.addItem(f"{item['run_id']} · {Path(item['path']).name}",item)
        self.overlay_context.setText(f"Project: {self.project.name} · Experiment: {self.project.config.get('experiment',{}).get('name','Unknown')} · Dataset: {self.project.config.get('input',{}).get('dataset_name','Unknown')}")
    def _apply_selected_overlay(self):
        card=self.cards.currentWidget();item=self.overlay_table.currentData()
        if not isinstance(card,PathwayCard) or not item:return
        fields=suggested_fields(item["columns"],self.layer_type.currentText())
        if not fields["identifier_column"]:self.status.setText("The selected table has no supported explicit identifier column; no correspondence was inferred.");return
        frame=load_frozen_table(Path(item["path"]),self.project.root);source=OverlaySource(self.layer_type.currentText(),item["run_id"],item["project"],item["relative_path"],"explicit",context={"experiment":item["experiment"],"dataset":item["dataset"],"source_path":item["relative_path"]},**fields);layer=build_layer(card.model,frame,source);card.set_layers([*card.layers,layer][-2:]);self._persist()
    def _clear_overlays(self):
        card=self.cards.currentWidget()
        if isinstance(card,PathwayCard):card.set_layers([]);self._persist()
    def search(self):
        if not self.repositories:return
        selected=self.source.currentData();repositories=([self.repositories[selected]] if selected in self.repositories else []) if selected else list(self.repositories.values());frames=[repository.search(self.query.text(),organism=self.organism.currentData() or "",category=self.category.text(),exact=bool(self.exact.currentData())) for repository in repositories];frame=pd.concat([item for item in frames if not item.empty],ignore_index=True,sort=False) if any(not item.empty for item in frames) else pd.DataFrame()
        columns=("pathway_id","name","organism_code","category","source","version","snapshot_id","has_structure","has_diagram","map_scope","inference_status","tax_id");self.results.setColumnCount(len(columns));self.results.setHorizontalHeaderLabels(columns);self.results.setRowCount(len(frame))
        for row,record in enumerate(frame.to_dict("records")):
            for column,name in enumerate(columns):self.results.setItem(row,column,scientific_item(record.get(name,""),name))
        size_scientific_headers(self.results)
        self.results.setColumnHidden(columns.index("tax_id"),True)
        states=" | ".join(f"{name}: {repository.state}" for name,repository in self.repositories.items());self.status.setText(f"{len(frame)} pathway(s). {states} No online query was performed.")
    def _open_selected(self):
        if self.results.currentRow()<0 or not self.project:return
        headers={self.results.horizontalHeaderItem(column).text():column for column in range(self.results.columnCount())};value=lambda name:self.results.item(self.results.currentRow(),headers[name]).text();self.open_reference(PathwayRef(value("source"),value("pathway_id"),value("organism_code"),value("tax_id"),value("snapshot_id"),str(self.project.root)))
    def open_pathway(self,source,pathway_id,organism="",snapshot="",project_context="",experimental_context=None):
        normalized="Reactome" if source.casefold()=="reactome" else "KEGG" if source.casefold()=="kegg" else ""
        if not normalized:raise ValueError(f"Unsupported pathway source: {source}.")
        repository=(ReactomePathwayRepository(self.manager,snapshot or None) if normalized=="Reactome" else KEGGPathwayRepository(self.manager,snapshot or None));catalog=repository.catalog();rows=catalog[catalog.pathway_id.eq(pathway_id)]
        if rows.empty:raise LookupError(f"{normalized} pathway {pathway_id} is unavailable in the requested snapshot.")
        row=rows.iloc[0]
        if organism and organism!=str(row.organism_code):raise ValueError(f"Pathway {pathway_id} belongs to organism scope {row.organism_code}, not {organism}.")
        self.open_reference(PathwayRef(normalized,pathway_id,organism or str(row.organism_code),str(row.tax_id),repository.snapshot.name,project_context,experimental_context or {}))
    def open_reference(self,reference,record_history=True):
        if reference.key in self._cards:
            self._requested_key=reference.key;self.cards.setCurrentWidget(self._cards[reference.key])
            if record_history:self._history=self._history[:self._history_index+1]+[reference];self._history_index=len(self._history)-1;self._update_navigation();self._persist()
            return
        repository=ReactomePathwayRepository(self.manager,reference.snapshot_id) if reference.source.casefold()=="reactome" else KEGGPathwayRepository(self.manager,reference.snapshot_id);token=reference.key
        if record_history:self._requested_key=token
        placeholder=QLabel("Loading pathway from the installed snapshot…");placeholder.setWordWrap(True);self._cards[token]=placeholder;self._refs[token]=reference;self.cards.addTab(placeholder,reference.pathway_id)
        if not self._restoring or token==self._requested_key:self.cards.setCurrentWidget(placeholder)
        worker=PathwayLoadWorker(repository,reference.pathway_id,token,QApplication.instance());self._workers[token]=worker;worker.loaded.connect(self._loaded);worker.failed.connect(self._failed);worker.finished.connect(lambda t=token:self._workers.pop(t,None));worker.finished.connect(worker.deleteLater);worker.start()
        if record_history:self._history=self._history[:self._history_index+1]+[reference];self._history_index=len(self._history)-1
        self._update_navigation();self._persist()
    def _loaded(self,model,token):
        old=self._cards.get(token)
        if old is None:return
        index=self.cards.indexOf(old)
        if index<0:return
        if token in self._refs:
            model.reference=self._refs[token]
        card=PathwayCard(model,self.open_reference,self._open_protein);self.cards.removeTab(index);old.deleteLater();self.cards.insertTab(index,card,model.reference.pathway_id);self._cards[token]=card
        settings=self.project.config.get("pathway_overlay_settings",{}).get(token,{}) if self.project else {}
        restored=[]
        for value in settings.get("sources",[]):
            try:
                source=OverlaySource(**value);restored.append(build_layer(model,load_frozen_table(Path(source.project)/source.table,Path(source.project)),source))
            except (OSError,ValueError,TypeError):continue
        card.opacity.setValue(int(settings.get("opacity",65)));card.mode.setCurrentIndex(int(settings.get("mode",0)));card.set_layers(restored)
        card.overlay_enabled.setChecked(bool(settings.get("overlay_enabled",True)))
        card.opacity.sliderReleased.connect(self._persist)
        card.mode.currentIndexChanged.connect(self._persist)
        card.overlay_enabled.toggled.connect(self._persist)
        if token==self._requested_key:self.cards.setCurrentIndex(index)
        self._persist()
    def _acquire_selected(self):
        card=self.cards.currentWidget()
        key=next((key for key,widget in self._cards.items() if widget is card),None)
        if not key or key in self._workers:
            self.status.setText("Open a pathway and wait for its current operation to finish.")
            return
        reference=self._refs[key]
        if reference.source.casefold()=="kegg":
            terms="Confirm that you are an academic user acquiring these resources for academic use. KEGG REST terms apply. Resources can only be attached when the recorded release agrees."
            repository=KEGGPathwayRepository(self.manager,reference.snapshot_id)
        else:
            terms="Reactome data are CC0; diagrams are CC BY 4.0. Only the recorded release will be requested."
            repository=ReactomePathwayRepository(self.manager,reference.snapshot_id)
        question=f"Acquire missing resources for {reference.pathway_id}?\n\n{terms}"
        if QMessageBox.question(self,"Acquire pathway resources",question)!=QMessageBox.StandardButton.Yes:
            return
        self._persist()
        self.status.setText(f"Checking and acquiring resources for {reference.pathway_id}…")
        worker=PathwayLoadWorker(repository,reference.pathway_id,key,QApplication.instance(),acquire=reference)
        self._workers[key]=worker
        worker.loaded.connect(self._loaded)
        worker.loaded.connect(lambda *_:self.status.setText("Pathway resources checked. See the diagram and provenance for availability."))
        worker.failed.connect(self._failed)
        worker.finished.connect(lambda:self._workers.pop(key,None))
        worker.finished.connect(worker.deleteLater)
        worker.start()
    def _failed(self,message,token):
        widget=self._cards.get(token)
        if isinstance(widget,QLabel):widget.setText(message)
        self.status.setText(message)
    def _open_protein(self,model,entity_id):
        from ..core.protein_explorer import BiologicalIdentity
        entity=next((item for item in model.entities if item.entity_id==entity_id),None)
        if not entity:return
        accession=str(entity.attributes.get("uniprot_accession","")).strip()
        if not accession:return
        isoform=accession if "-" in accession else "";kind="isoform" if isoform else "protein";identifiers={"uniprot_accession":(accession,),"original_id":(entity.original_identifier,)}
        self.protein_requested.emit(BiologicalIdentity(
            key="|".join((model.reference.tax_id, kind, accession.casefold(), model.reference.snapshot_id)),
            entity_type=kind, resolution_state=entity.resolution_state,
            tax_id=model.reference.tax_id, organism="Homo sapiens",
            source_row=entity.original_identifier, dataset="Reactome native graph entity",
            identifiers=identifiers, mapping_source="Reactome native graph",
            description=entity.name,
            context={"project":str(self.project.root) if self.project else "","source_module":"pathway_explorer","source_run_id":model.reference.snapshot_id,"snapshot":model.reference.snapshot_id,"source_record":{"pathway_id":model.reference.pathway_id,"reactome_entity_id":entity.original_identifier}}))
    def _close_tab(self,index):
        widget=self.cards.widget(index);key=next((key for key,value in self._cards.items() if value is widget),None);self.cards.removeTab(index)
        if key:self._cards.pop(key,None);self._refs.pop(key,None)
        widget.deleteLater();self._persist()
    def _move(self,delta):
        target=self._history_index+delta
        if 0<=target<len(self._history):self._history_index=target;self.open_reference(self._history[target],False)
        self._update_navigation()
    def _update_navigation(self):self.back.setEnabled(self._history_index>0);self.forward.setEnabled(0<=self._history_index<len(self._history)-1)
    def _persist(self):
        if self.project and not self._restoring:
            current=self.cards.currentWidget();selected=next((key for key,value in self._cards.items() if value is current),"");save_navigation_state(self.project,self._refs.values(),selected,self._history,self._history_index)
            settings=self.project.config.setdefault("pathway_overlay_settings",{})
            for key,card in self._cards.items():
                if isinstance(card,PathwayCard):settings[key]={"opacity":card.opacity.value(),"mode":card.mode.currentIndex(),"overlay_enabled":card.overlay_enabled.isChecked(),"sources":[layer.context.get("source",{}) for layer in card.layers]}
            self.project.save()
    def is_running(self):return any(worker.isRunning() for worker in self._workers.values())
