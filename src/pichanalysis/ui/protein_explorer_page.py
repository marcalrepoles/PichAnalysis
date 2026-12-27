from __future__ import annotations
from .compact_controls import ActionBar
from .dialog_folders import remembered_directory

from pathlib import Path

import pandas as pd
from PySide6.QtCore import Qt, QThread, Signal, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (QApplication, QComboBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QSplitter, QTabWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from ..core.project import Project
from ..core.protein_explorer import (BiologicalIdentity, ProteinExplorerService,
    load_navigation_state, save_navigation_state)
from ..core.protein_annotations import ProteinAnnotationService, AnnotationResult


def _fill(table: QTableWidget, frame: pd.DataFrame) -> None:
    table.clear()
    table.setRowCount(len(frame))
    table.setColumnCount(len(frame.columns))
    table.setHorizontalHeaderLabels([str(item) for item in frame.columns])
    for row in range(len(frame)):
        for column, name in enumerate(frame.columns):
            table.setItem(row, column, QTableWidgetItem(str(frame.iloc[row, column])))
    table.setSortingEnabled(True)


class AnnotationWorker(QThread):
    completed = Signal(object, str)
    def __init__(self, service, section, identity, token, parent=None):
        super().__init__(parent); self.service, self.section, self.identity, self.token = service, section, identity, token
    def run(self): self.completed.emit(self.service.query(self.section, self.identity), self.token)


class AnnotationSection(QWidget):
    def __init__(self, service, section, identity, opener, database_manager_opener=None, parent=None):
        super().__init__(parent); self.service, self.section, self.identity, self.opener = service, section, identity, opener
        self.result = None; self.worker = None; self.token = identity.key + ":" + section
        layout=QVBoxLayout(self); bar=QHBoxLayout(); self.load=QPushButton("Load annotations"); self.export=QPushButton("Export section"); self.export.setEnabled(False)
        self.open_record=QPushButton("Open selected link" if section=="External Resources" else "Open selected entity in a new tab"); self.open_record.setVisible(section in {"Interactions","Complexes","External Resources"})
        self.open_databases=QPushButton("Open Database Manager");self.filter=QLineEdit();self.filter.setPlaceholderText("Filter displayed records")
        self.previous_page=QPushButton("Previous page");self.next_page=QPushButton("Next page");self.page_label=QLabel("")
        bar.addWidget(self.load);bar.addWidget(self.export);bar.addWidget(self.open_record);bar.addStretch();layout.addLayout(bar)
        paging=QHBoxLayout();paging.addWidget(self.previous_page);paging.addWidget(self.next_page);paging.addWidget(self.page_label);paging.addStretch()
        layout.addWidget(self.filter);layout.addLayout(paging);layout.addWidget(self.open_databases)
        self.state=QLabel("Not loaded. Databases are queried only on request.");self.state.setWordWrap(True);layout.addWidget(self.state)
        self.tables=QTabWidget();layout.addWidget(self.tables)
        self._frames={};self._pages={};self.page_size=250
        self.load.clicked.connect(self.start);self.export.clicked.connect(self.export_result);self.open_record.clicked.connect(self.open_selected)
        if database_manager_opener:self.open_databases.clicked.connect(database_manager_opener)
        else:self.open_databases.setEnabled(False)
        self.filter.textChanged.connect(self.apply_filter)
        self.previous_page.clicked.connect(lambda:self.change_page(-1));self.next_page.clicked.connect(lambda:self.change_page(1));self.tables.currentChanged.connect(lambda *_:self.render_page())
    def start(self):
        if self.worker and self.worker.isRunning(): return
        self.load.setEnabled(False);self.state.setText("Querying installed databases…")
        self.worker=AnnotationWorker(self.service,self.section,self.identity,self.token,QApplication.instance());self.worker.completed.connect(self.show_result);self.worker.finished.connect(self._worker_finished);self.worker.finished.connect(self.worker.deleteLater);self.worker.start()
    def _worker_finished(self):
        self.worker=None
    def show_result(self,result,token):
        if token!=self.token:return
        self.result=result;self.tables.clear();self._frames={};self._pages={};self.state.setText(result.state+(("\n"+" ".join(result.limitations)) if result.limitations else ""))
        for name,frame in result.tables.items():
            if not frame.empty:
                table=QTableWidget();self._frames[table]=frame.reset_index(drop=True);self._pages[table]=0;self.tables.addTab(table,name);self._render(table)
        self.load.setEnabled(True);self.export.setEnabled(True)
        self.apply_filter(self.filter.text())
    def _render(self,table):
        frame=self._frames.get(table,pd.DataFrame());page=self._pages.get(table,0);start=page*self.page_size;_fill(table,frame.iloc[start:start+self.page_size])
    def render_page(self):
        table=self.tables.currentWidget()
        if table not in self._frames:self.page_label.setText("");return
        frame=self._frames[table];page=self._pages[table];total=max(1,(len(frame)+self.page_size-1)//self.page_size)
        self.page_label.setText(f"Page {page+1} of {total} · {len(frame)} records");self.previous_page.setEnabled(page>0);self.next_page.setEnabled(page+1<total)
    def change_page(self,delta):
        table=self.tables.currentWidget()
        if table not in self._frames:return
        total=max(1,(len(self._frames[table])+self.page_size-1)//self.page_size);self._pages[table]=max(0,min(total-1,self._pages[table]+delta));self._render(table);self.render_page();self.apply_filter(self.filter.text())
    def apply_filter(self,text):
        needle=text.casefold().strip()
        for index in range(self.tables.count()):
            table=self.tables.widget(index)
            for row in range(table.rowCount()):
                table.setRowHidden(row,bool(needle) and not any(needle in (table.item(row,column).text().casefold() if table.item(row,column) else "") for column in range(table.columnCount())))
    def export_result(self):
        folder=remembered_directory(self,"table_export","Export biological annotations")
        if folder and self.result:self.service.export(self.result,self.identity,Path(folder))
    def open_selected(self):
        table=self.tables.currentWidget()
        if not isinstance(table,QTableWidget) or table.currentRow()<0:return
        columns={table.horizontalHeaderItem(i).text():i for i in range(table.columnCount())}
        if self.section=="External Resources" and "url" in columns:
            item=table.item(table.currentRow(),columns["url"])
            if item:QDesktopServices.openUrl(QUrl(item.text()))
            return
        for key,kind in (("interactor_uniprot_accession","protein"),("uniprot_accession","protein"),("canonical_uniprot","protein"),
                         ("interactor_gene_symbol","gene"),("gene_symbol","gene"),("ncbi_gene_id","gene"),
                         ("string_protein_id","protein"),("interactor_biogrid_id","protein")):
            if key in columns:
                value=table.item(table.currentRow(),columns[key]).text().strip()
                if value:
                    canonical=("uniprot_accession" if "uniprot" in key or key=="canonical_uniprot" else
                               "gene_symbol" if "gene_symbol" in key else "string_protein_id" if key=="string_protein_id" else "biogrid_id" if "biogrid" in key else key)
                    tax=self.identity.tax_id
                    if "interactor_tax_id" in columns and table.item(table.currentRow(),columns["interactor_tax_id"]):tax=table.item(table.currentRow(),columns["interactor_tax_id"]).text() or tax
                    identity=BiologicalIdentity("|".join((tax,kind,value.casefold(),"interaction")),kind,
                        "Identity obtained from an installed interaction database",tax,self.identity.organism,"","External entity",{canonical:(value,)},self.section)
                    self.opener(identity);return


class EntityCard(QWidget):
    def __init__(self, service: ProteinExplorerService, identity: BiologicalIdentity, annotation_service=None, opener=None, database_manager_opener=None, historical_opener=None, source_opener=None, network_opener=None, parent=None):
        super().__init__(parent)
        self.service, self.identity = service, identity
        layout = QVBoxLayout(self)
        heading = QLabel(f"<h2>{identity.display_name}</h2><p>{identity.entity_type.replace('_', ' ').title()} · "
                         f"{identity.organism or 'Organism unavailable'} ({identity.tax_id or 'Taxonomy ID unavailable'})</p>")
        layout.addWidget(heading)
        sections = QTabWidget()
        sections.addTab(self._overview(network_opener), "Overview")
        sections.addTab(self._experimental(), "Experimental Data")
        sections.addTab(self._historical(historical_opener,source_opener),"Historical Results")
        for name in ("Localization", "Biological Functions", "Pathways", "Domains", "Complexes",
                     "Interactions", "mtDNA Evidence", "External Resources"):
            sections.addTab(AnnotationSection(annotation_service,name,identity,opener,database_manager_opener) if annotation_service else QLabel("Database manager unavailable."),name)
        layout.addWidget(sections)

    def _historical(self,opener,source_opener):
        page=QWidget();layout=QVBoxLayout(page);state,frame=self.service.historical_results(self.identity);notice=QLabel(state);notice.setWordWrap(True);layout.addWidget(notice)
        source=QPushButton("Return to source result");source.setEnabled(bool(self.identity.context.get("source_module") and self.identity.context.get("source_run_id")));layout.addWidget(source)
        source.clicked.connect(lambda:source_opener(self.identity.context) if source_opener else None)
        table=QTableWidget();_fill(table,frame);layout.addWidget(table);button=QPushButton("Open selected historical result");layout.addWidget(button)
        def open_result():
            if not opener or table.currentRow()<0:return
            headers={table.horizontalHeaderItem(i).text():i for i in range(table.columnCount())}
            value=lambda name:table.item(table.currentRow(),headers[name]).text() if name in headers and table.item(table.currentRow(),headers[name]) else ""
            opener(value("module"),value("run_id"),value("target") or self.identity.display_name,value("record_type"),value("source_row"))
        button.clicked.connect(open_result);return page

    def _overview(self,network_opener=None) -> QWidget:
        page, form = QWidget(), QFormLayout()
        page.setLayout(form)
        ids = self.identity.identifiers
        value = lambda key: "; ".join(ids.get(key, ())) or "Unavailable"
        fields = (("Recommended protein name", value("protein_name")), ("Gene symbol", value("gene_symbol")),
            ("Gene name", value("gene_name")), ("Aliases", value("aliases") if ids.get("aliases") else value("synonyms")),
            ("Organism", self.identity.organism or "Unavailable"), ("Taxonomy ID", self.identity.tax_id or "Unavailable"),
            ("Original identifiers", value("original_id")),
            ("Mapped identifiers", "; ".join(f"{key}: {', '.join(values)}" for key, values in ids.items() if key not in {"original_id", "input_id"}) or "Unavailable"),
            ("Entity type", self.identity.entity_type.replace("_", " ").title()),
            ("Gene/protein/isoform relations", "Unavailable in current project metadata"),
            ("Description", self.identity.description or "Unavailable"),
            ("Information source", self.identity.mapping_source or "Unavailable"),
            ("Identity resolution", self.identity.resolution_state or "Unavailable"),
            ("Source project", str(self.identity.context.get("project") or "Unavailable")),
            ("Source module", str(self.identity.context.get("source_module") or "Unavailable")),
            ("Source run", str(self.identity.context.get("source_run_id") or "Unavailable")),
            ("Experiment / dataset", " / ".join(str(self.identity.context.get(key) or "Unavailable") for key in ("experiment","dataset"))),
            ("Contrast", str(self.identity.context.get("contrast") or "Unavailable")),
            ("Database snapshot", str(self.identity.context.get("snapshot") or "Unavailable")))
        for label, text in fields:
            item = QLabel(text); item.setWordWrap(True); form.addRow(label + ":", item)
        button=QPushButton("Open in Network Explorer");button.setEnabled(bool(network_opener));button.clicked.connect(lambda:network_opener(self.identity) if network_opener else None);form.addRow(button)
        return page

    def _experimental(self) -> QWidget:
        page, layout = QWidget(), QVBoxLayout()
        page.setLayout(layout)
        selectors = QHBoxLayout()
        runs = self.service.runs()
        self.presence_run, self.differential_run, self.comparison_run = QComboBox(), QComboBox(), QComboBox()
        for label, combo, values in (("Presence/Absence", self.presence_run, runs["presence"]),
                                      ("Differential", self.differential_run, runs["differential"]),
                                      ("Comparison", self.comparison_run, runs["comparison"])):
            combo.addItem("Select a historical run", None)
            for run_id in values: combo.addItem(run_id, run_id)
            selectors.addWidget(QLabel(label)); selectors.addWidget(combo)
        refresh, export = QPushButton("Load selected runs"), QPushButton("Export presented data")
        selectors.addWidget(refresh); selectors.addWidget(export); layout.addLayout(selectors)
        self.state = QLabel("Historical results are never selected silently.")
        self.state.setWordWrap(True); layout.addWidget(self.state)
        self.tables = QTabWidget(); layout.addWidget(self.tables)
        refresh.clicked.connect(self.refresh)
        export.clicked.connect(self.export_data)
        self._add_table("Original values", self.service.original_values(self.identity))
        if self.tables.count() == 0:
            self.state.setText("Identifier absent from the imported table or no quantitative columns are configured.")
        return page

    def _add_table(self, name: str, frame: pd.DataFrame) -> None:
        if frame.empty: return
        table = QTableWidget(); _fill(table, frame); self.tables.addTab(table, name)

    def refresh(self) -> None:
        self.tables.clear()
        self._add_table("Original values", self.service.original_values(self.identity))
        presence = self.service.presence(self.identity, self.presence_run.currentData())
        for name, frame in presence.get("tables", {}).items(): self._add_table("Presence: " + name, frame)
        differential = self.service.differential(self.identity, self.differential_run.currentData())
        self._add_table("Differential", differential.get("table", pd.DataFrame()))
        comparison = self.service.comparison(self.identity, self.comparison_run.currentData())
        for name, frame in comparison.get("tables", {}).items(): self._add_table("Comparison: " + name, frame)
        self.state.setText(" | ".join((presence["state"], differential["state"], comparison["state"])))

    def export_data(self) -> None:
        folder = remembered_directory(self,"table_export", "Export experimental data")
        if folder:
            self.service.export(self.identity, Path(folder), presence_run=self.presence_run.currentData(),
                differential_run=self.differential_run.currentData(), comparison_run=self.comparison_run.currentData())


class ProteinExplorerPage(QWidget):
    """Project-scoped identity search and reusable entity-card entry point."""
    database_manager_requested = Signal()
    historical_result_requested = Signal(str,str,str,str,str)
    source_result_requested = Signal(object)
    network_requested = Signal(object)

    def __init__(self, database_manager=None, parent=None):
        super().__init__(parent)
        self.project = None
        self.service = None
        self.database_manager = database_manager
        self.annotation_service = None
        self._identities: dict[str, BiologicalIdentity] = {}
        self._history: list[BiologicalIdentity] = []
        self._history_index = -1
        self._restoring = False
        layout = QVBoxLayout(self)
        toolbar = ActionBar()
        self.back, self.forward = QPushButton("Back"), QPushButton("Forward")
        self.query, self.entity_filter, self.organism_filter = QLineEdit(), QComboBox(), QComboBox()
        self.query.setPlaceholderText("Gene, protein, accession or other supported identifier")
        self.entity_filter.addItem("All entity types", "")
        for value in ("gene", "protein", "isoform", "protein_group", "experimental_feature", "unresolved", "ambiguous"):
            self.entity_filter.addItem(value.replace("_", " ").title(), value)
        self.organism_filter.addItem("All project organisms", "")
        search, open_button = QPushButton("Search"), QPushButton("Open selected entity")
        for widget in (self.back, self.forward, self.query, self.entity_filter, self.organism_filter, search, open_button): toolbar.addWidget(widget)
        layout.addLayout(toolbar)
        self.results = QTableWidget(0, 9)
        self.results.setHorizontalHeaderLabels(["Match", "Name", "Identifiers", "Organism", "Taxonomy ID",
            "Entity type", "Dataset", "Experimental data", "Identification source"])
        self.results.setSortingEnabled(True)
        self.cards = QTabWidget(); self.cards.setTabsClosable(True)
        splitter=QSplitter(Qt.Orientation.Vertical)
        splitter.addWidget(self.results)
        splitter.addWidget(self.cards)
        splitter.setStretchFactor(0,1)
        splitter.setStretchFactor(1,4)
        layout.addWidget(splitter,1)
        show_search=QPushButton("Show search results")
        show_search.setCheckable(True)
        show_search.setChecked(True)
        show_search.toggled.connect(self.results.setVisible)
        toolbar.addWidget(show_search)
        search.clicked.connect(self.search); self.query.returnPressed.connect(self.search)
        open_button.clicked.connect(self._open_selected); self.results.cellDoubleClicked.connect(lambda *_: self._open_selected())
        self.cards.tabCloseRequested.connect(self._close_tab); self.cards.currentChanged.connect(lambda *_: self._persist())
        self.back.clicked.connect(lambda: self._move_history(-1)); self.forward.clicked.connect(lambda: self._move_history(1))
        self._update_navigation()

    def set_project(self, project: Project) -> None:
        self._restoring = True
        self.project, self.service = project, ProteinExplorerService(project)
        self.annotation_service = ProteinAnnotationService(project,self.database_manager) if self.database_manager else None
        self.results.setRowCount(0); self.cards.clear(); self._identities.clear()
        self.organism_filter.clear(); self.organism_filter.addItem("All project organisms", "")
        seen = sorted({(item.organism, item.tax_id) for item in self.service.identities()})
        for organism, tax_id in seen: self.organism_filter.addItem(f"{organism or 'Unknown'} ({tax_id or 'unknown'})", tax_id)
        state = load_navigation_state(project)
        self._history = [BiologicalIdentity.from_dict(item) for item in state.get("history", [])]
        self._history_index = min(int(state.get("history_index", len(self._history) - 1)), len(self._history) - 1)
        for item in state.get("open_tabs", []): self.open_identity(BiologicalIdentity.from_dict(item), record_history=False)
        selected = state.get("selected_key", "")
        if selected in self._identities:
            self.cards.setCurrentIndex(list(self._identities).index(selected))
        self._restoring = False
        self._update_navigation()

    def search(self) -> None:
        if not self.service: return
        hits = self.service.search(self.query.text(), entity_type=self.entity_filter.currentData(),
                                   tax_id=self.organism_filter.currentData())
        if self.annotation_service:
            existing={hit.identity.key for hit in hits}
            hits.extend(hit for hit in self.annotation_service.search_external(self.query.text(),self.organism_filter.currentData())
                        if hit.identity.key not in existing and (not self.entity_filter.currentData() or hit.identity.entity_type==self.entity_filter.currentData()))
            hits.sort(key=lambda hit:(hit.match_type!="Exact",hit.identity.display_name.casefold(),hit.identity.key))
        self.results.setSortingEnabled(False); self.results.setRowCount(len(hits))
        for row, hit in enumerate(hits):
            values = (hit.match_type, hit.identity.display_name,
                "; ".join(f"{key}: {', '.join(items)}" for key, items in hit.identity.identifiers.items()),
                hit.identity.organism or "Unavailable", hit.identity.tax_id or "Unavailable",
                hit.identity.entity_type.replace("_", " ").title(), hit.identity.dataset,
                "Available" if hit.experimental_data else "Not available", hit.identity.mapping_source)
            for column, value in enumerate(values): self.results.setItem(row, column, QTableWidgetItem(value))
            self.results.item(row, 0).setData(Qt.ItemDataRole.UserRole, hit.identity)
        self.results.setSortingEnabled(True)

    def _open_selected(self) -> None:
        item = self.results.item(self.results.currentRow(), 0)
        if item: self.open_identity(item.data(Qt.ItemDataRole.UserRole))

    def open_identity(self, identity: BiologicalIdentity, *, record_history: bool = True) -> None:
        """Reusable entry point for later cross-module navigation."""
        if not self.service: return
        if identity.key in self._identities:
            self.cards.setCurrentIndex(list(self._identities).index(identity.key))
        else:
            self._identities[identity.key] = identity
            self.cards.addTab(EntityCard(self.service, identity, self.annotation_service, self.open_identity,
                                         self.database_manager_requested.emit,self.historical_result_requested.emit,
                                         self.source_result_requested.emit,self.network_requested.emit), identity.display_name)
            self.cards.setCurrentIndex(self.cards.count() - 1)
        if record_history:
            self._history = self._history[:self._history_index + 1]
            self._history.append(identity); self._history_index = len(self._history) - 1
        self._update_navigation(); self._persist()

    def _close_tab(self, index: int) -> None:
        key = list(self._identities)[index]; self._identities.pop(key); self.cards.removeTab(index); self._persist()

    def _move_history(self, delta: int) -> None:
        target = self._history_index + delta
        if 0 <= target < len(self._history):
            self._history_index = target; self.open_identity(self._history[target], record_history=False)
        self._update_navigation()

    def _update_navigation(self) -> None:
        self.back.setEnabled(self._history_index > 0)
        self.forward.setEnabled(0 <= self._history_index < len(self._history) - 1)

    def _persist(self) -> None:
        if self.project and not self._restoring:
            current = self.cards.currentIndex()
            selected = list(self._identities)[current] if 0 <= current < len(self._identities) else ""
            save_navigation_state(self.project, self._identities.values(), selected, self._history, self._history_index)

    def is_running(self) -> bool:
        application=QApplication.instance()
        return bool(application and any(worker.isRunning() for worker in application.findChildren(AnnotationWorker)))
