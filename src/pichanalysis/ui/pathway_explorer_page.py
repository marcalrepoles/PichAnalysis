"""Project-scoped, local-only KEGG Pathway Explorer."""
from __future__ import annotations

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QColor, QBrush, QPen, QPixmap
from PySide6.QtWidgets import (QApplication, QComboBox, QFormLayout, QGraphicsItem,
    QGraphicsPixmapItem, QGraphicsRectItem, QGraphicsScene, QGraphicsView, QHBoxLayout,
    QAbstractItemView, QLabel, QLineEdit, QPushButton, QSplitter, QTabWidget, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget)

from ..core.pathway_explorer import (KEGGPathwayRepository, PathwayModel, PathwayRef,
    load_navigation_state, save_navigation_state)


class PathwayLoadWorker(QThread):
    loaded = Signal(object, str)
    failed = Signal(str, str)
    def __init__(self, repository, pathway_id, token, parent=None):
        super().__init__(parent); self.repository=repository; self.pathway_id=pathway_id; self.token=token
    def run(self):
        try:self.loaded.emit(self.repository.load(self.pathway_id),self.token)
        except Exception as error:self.failed.emit(str(error),self.token)


class PathwayGraphicsView(QGraphicsView):
    element_selected = Signal(str)
    def __init__(self):
        super().__init__();self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag);self.setRenderHints(self.renderHints())
        self._scene=QGraphicsScene(self);self.setScene(self._scene);self._rectangles={};self._model=None
    def show_model(self,model:PathwayModel):
        self._scene.clear();self._rectangles={};self._model=model
        if model.image_path and model.image_path.is_file():
            pixmap=QPixmap(str(model.image_path));self._scene.addItem(QGraphicsPixmapItem(pixmap));self._scene.setSceneRect(pixmap.rect())
        for graphic in model.graphics if model.provenance.get("image_structure_compatible",True) else []:
            if None in (graphic.x,graphic.y,graphic.width,graphic.height):continue
            item=QGraphicsRectItem(graphic.x-graphic.width/2,graphic.y-graphic.height/2,graphic.width,graphic.height)
            item.setData(0,graphic.graphic_id);item.setPen(QPen(QColor(0,0,0,0)));item.setBrush(QBrush(Qt.BrushStyle.NoBrush))
            item.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIsSelectable);self._scene.addItem(item);self._rectangles[graphic.graphic_id]=item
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
    def zoom(self,factor):self.scale(factor,factor)
    def fit(self):
        if not self._scene.sceneRect().isEmpty():self.fitInView(self._scene.sceneRect(),Qt.AspectRatioMode.KeepAspectRatio)
    def reset_view(self):self.resetTransform()


class PathwayCard(QWidget):
    def __init__(self,model:PathwayModel,parent=None):
        super().__init__(parent);self.model=model
        layout=QVBoxLayout(self);heading=QLabel(f"<h2>{model.title}</h2><p>{model.reference.pathway_id} · {model.reference.organism_code or 'Reference map'} · snapshot {model.reference.snapshot_id}</p>")
        heading.setWordWrap(True);layout.addWidget(heading)
        controls=QHBoxLayout();self.zoom_in=QPushButton("Zoom In");self.zoom_out=QPushButton("Zoom Out");self.fit=QPushButton("Fit to View");self.reset=QPushButton("Reset View")
        for button in (self.zoom_in,self.zoom_out,self.fit,self.reset):controls.addWidget(button)
        controls.addStretch();layout.addLayout(controls)
        splitter=QSplitter();self.view=PathwayGraphicsView();splitter.addWidget(self.view)
        panels=QTabWidget();self.info=QLabel();self.info.setWordWrap(True);self.component_page=QWidget();component_layout=QVBoxLayout(self.component_page);self.component_filter=QLineEdit();self.component_filter.setPlaceholderText("Filter documented components");self.components=QTableWidget();self.components.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection);component_layout.addWidget(self.component_filter);component_layout.addWidget(self.components);self.details=QLabel("Select a component or graphical element.");self.details.setWordWrap(True);self.relations=QTableWidget();self.reactions=QTableWidget()
        panels.addTab(self.info,"Pathway Information");panels.addTab(self.component_page,"Components");panels.addTab(self.relations,"Relations");panels.addTab(self.reactions,"Reactions");panels.addTab(self.details,"Selected Entity");splitter.addWidget(panels);splitter.setStretchFactor(0,3);splitter.setStretchFactor(1,2);layout.addWidget(splitter)
        self.view.show_model(model);self._populate();self.zoom_in.clicked.connect(lambda:self.view.zoom(1.25));self.zoom_out.clicked.connect(lambda:self.view.zoom(.8));self.fit.clicked.connect(self.view.fit);self.reset.clicked.connect(self.view.reset_view)
        self.view.element_selected.connect(self.select_graphic);self.components.cellClicked.connect(self.select_component);self.component_filter.textChanged.connect(self.filter_components)
    def _populate(self):
        p=self.model.provenance;limits="<br>".join(self.model.limitations) or "None recorded"
        self.info.setText(f"<b>Source:</b> KEGG<br><b>Version:</b> {p.get('version','Unknown')}<br><b>Snapshot:</b> {self.model.reference.snapshot_id}<br><b>Taxonomy ID:</b> {self.model.reference.tax_id or 'Unknown'}<br><b>Structure:</b> {'Available' if self.model.kgml_path else 'Unavailable'}<br><b>Official diagram:</b> {'Available' if self.model.image_path else 'Unavailable'}<br><b>License:</b> {p.get('license','Unknown')}<br><b>Limitations:</b> {limits}")
        occurrences={entity.entity_id:[graphic.graphic_id for graphic in self.model.entity_occurrences(entity.entity_id)] for entity in self.model.entities}
        self.components.setColumnCount(9);self.components.setHorizontalHeaderLabels(("Original identifier","Name","Entity type","Organism","Mapped identifiers","Graphical elements","Documented relations","Source","Identity resolution"));self.components.setRowCount(len(self.model.entities))
        for row,entity in enumerate(self.model.entities):
            entry_ids={graphic.entry_id for graphic in self.model.entity_occurrences(entity.entity_id)}
            related=[f"{relation.entry1}-{relation.entry2}:{relation.relation_type}" for relation in self.model.relations if relation.entry1 in entry_ids or relation.entry2 in entry_ids]
            values=(entity.original_identifier,entity.name,entity.entity_type,entity.organism_code,"; ".join(entity.mapped_identifiers),"; ".join(occurrences[entity.entity_id]),"; ".join(related),"KEGG",entity.resolution_state)
            for column,value in enumerate(values):self.components.setItem(row,column,QTableWidgetItem(value))
            self.components.item(row,0).setData(Qt.ItemDataRole.UserRole,entity.entity_id)
        self.components.setSortingEnabled(True)
        self._fill_table(self.relations,("Entry 1","Entry 2","Type","Subtypes"),[(item.entry1,item.entry2,item.relation_type,"; ".join(f"{name}:{value}" for name,value in item.subtypes)) for item in self.model.relations])
        self._fill_table(self.reactions,("Reaction","Entry","Type","Substrates","Products"),[(item.reaction_id,item.entry_id,item.reaction_type,"; ".join(item.substrates),"; ".join(item.products)) for item in self.model.reactions])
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
    def __init__(self,database_manager,parent=None):
        super().__init__(parent);self.manager=database_manager;self.project=None;self.repository=None;self._workers={};self._cards={};self._refs={};self._history=[];self._history_index=-1;self._restoring=False;self._requested_key=""
        layout=QVBoxLayout(self);bar=QHBoxLayout();self.back=QPushButton("Back");self.forward=QPushButton("Forward");self.query=QLineEdit();self.query.setPlaceholderText("Pathway identifier, name, category, gene or protein");self.organism=QComboBox();self.category=QLineEdit();self.category.setPlaceholderText("Category filter");self.exact=QComboBox();self.exact.addItem("Exact and partial matches",False);self.exact.addItem("Exact matches",True);self.search_button=QPushButton("Search");self.open_button=QPushButton("Open Selected Pathway")
        for widget in (self.back,self.forward,self.query,self.organism,self.category,self.exact,self.search_button,self.open_button):bar.addWidget(widget)
        layout.addLayout(bar);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.results=QTableWidget();layout.addWidget(self.results,2);self.cards=QTabWidget();self.cards.setTabsClosable(True);layout.addWidget(self.cards,5)
        self.search_button.clicked.connect(self.search);self.query.returnPressed.connect(self.search);self.open_button.clicked.connect(self._open_selected);self.results.cellDoubleClicked.connect(lambda *_:self._open_selected());self.cards.tabCloseRequested.connect(self._close_tab);self.cards.currentChanged.connect(lambda *_:self._persist());self.back.clicked.connect(lambda:self._move(-1));self.forward.clicked.connect(lambda:self._move(1));self._update_navigation()
    def set_project(self,project):
        self._restoring=True;self.project=project;self.repository=KEGGPathwayRepository(self.manager);self._cards.clear();self._refs.clear();self.cards.clear();self.results.clear();self.organism.clear();self.organism.addItem("All organisms","")
        catalog=self.repository.catalog();
        for value in sorted(catalog.organism_code.unique()) if not catalog.empty else []:self.organism.addItem(value,value)
        self.status.setText(self.repository.state);state=load_navigation_state(project);self._requested_key=str(state.get("selected_key",""));self._history=[PathwayRef(**item) for item in state.get("history",[])];self._history_index=min(int(state.get("history_index",len(self._history)-1)),len(self._history)-1)
        for item in state.get("open_tabs",[]):self.open_reference(PathwayRef(**item),record_history=False)
        self._restoring=False;self.search();self._update_navigation()
    def search(self):
        if not self.repository:return
        frame=self.repository.search(self.query.text(),organism=self.organism.currentData() or "",category=self.category.text(),exact=bool(self.exact.currentData()))
        columns=("pathway_id","name","organism_code","category","source","version","snapshot_id","has_structure","has_diagram","map_scope");self.results.setColumnCount(len(columns));self.results.setHorizontalHeaderLabels(columns);self.results.setRowCount(len(frame))
        for row,record in enumerate(frame.to_dict("records")):
            for column,name in enumerate(columns):self.results.setItem(row,column,QTableWidgetItem(str(record.get(name,""))))
        self.status.setText(self.repository.state if self.repository.state!="Ready" else f"{len(frame)} pathway(s) available from the installed snapshot. No online query was performed.")
    def _open_selected(self):
        if self.results.currentRow()<0 or not self.repository or not self.repository.snapshot:return
        pathway_id=self.results.item(self.results.currentRow(),0).text();row=self.repository.catalog();item=row[row.pathway_id.eq(pathway_id)].iloc[0]
        self.open_reference(PathwayRef("KEGG",pathway_id,str(item.organism_code),str(item.tax_id),str(item.snapshot_id),str(self.project.root)))
    def open_pathway(self,source,pathway_id,organism="",snapshot="",project_context="",experimental_context=None):
        if source.upper()!="KEGG":raise ValueError("This Pathway Explorer version supports KEGG only.")
        repository=KEGGPathwayRepository(self.manager,snapshot or None);catalog=repository.catalog();rows=catalog[catalog.pathway_id.eq(pathway_id)]
        if rows.empty:raise LookupError(f"KEGG pathway {pathway_id} is unavailable in the requested snapshot.")
        row=rows.iloc[0]
        if organism and organism!=str(row.organism_code):raise ValueError(f"Pathway {pathway_id} belongs to organism scope {row.organism_code}, not {organism}.")
        self.open_reference(PathwayRef("KEGG",pathway_id,organism or str(row.organism_code),str(row.tax_id),repository.snapshot.name,project_context,experimental_context or {}))
    def open_reference(self,reference,record_history=True):
        if reference.key in self._cards:
            self._requested_key=reference.key;self.cards.setCurrentWidget(self._cards[reference.key])
            if record_history:self._history=self._history[:self._history_index+1]+[reference];self._history_index=len(self._history)-1;self._update_navigation();self._persist()
            return
        repository=KEGGPathwayRepository(self.manager,reference.snapshot_id);token=reference.key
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
        card=PathwayCard(model);self.cards.removeTab(index);old.deleteLater();self.cards.insertTab(index,card,model.reference.pathway_id);self._cards[token]=card
        if token==self._requested_key:self.cards.setCurrentIndex(index)
        self._persist()
    def _failed(self,message,token):
        widget=self._cards.get(token)
        if isinstance(widget,QLabel):widget.setText(message)
        self.status.setText(message)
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
    def is_running(self):return any(worker.isRunning() for worker in self._workers.values())
