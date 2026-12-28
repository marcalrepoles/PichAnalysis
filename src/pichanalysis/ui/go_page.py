from __future__ import annotations
from .compact_controls import ActionBar
from .protein_selection import ProteinSelection
from .scientific_table import scientific_item, size_scientific_headers

from pathlib import Path

import pandas as pd
from PySide6.QtCore import Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox, QHBoxLayout,
    QLabel, QLineEdit, QPlainTextEdit, QProgressBar, QPushButton, QSpinBox,
    QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget,
)

from ..core.go_analysis import GOOutputs, available_sets, go_readiness, list_go_runs, read_go_outputs
from .analysis_layout import add_history_run, collapse_form, scrollable_configuration
from .figure_preview import FigurePreview
from ..core.project import Project


class GOPage(QWidget):
    run_requested=Signal(dict); export_table_requested=Signal(str); export_workbook_requested=Signal(); export_graph_requested=Signal(str); open_folder_requested=Signal()

    def __init__(self) -> None:
        super().__init__(); self.project:Project|None=None; self.outputs:GOOutputs|None=None
        self.target=QComboBox(); self.background=QComboBox(); self.manual_rows=ProteinSelection()
        self.ontology_checks={value:QCheckBox(value) for value in ("BP","MF","CC")}
        ontology_row=QWidget(); ontology_layout=QHBoxLayout(ontology_row); ontology_layout.setContentsMargins(0,0,0,0)
        for value,title in (("BP","Biological Process"),("MF","Molecular Function"),("CC","Cellular Component")):
            checkbox=self.ontology_checks[value]; checkbox.setChecked(True); checkbox.setToolTip(title); ontology_layout.addWidget(checkbox)
        ontology_layout.addStretch()
        self.evidence=QComboBox(); self.evidence.addItem("All evidence","all"); self.evidence.addItem("Exclude IEA","exclude_iea"); self.evidence.addItem("Experimental evidence only","experimental")
        self.fdr=QDoubleSpinBox(); self.fdr.setRange(.000001,1); self.fdr.setValue(.05); self.fdr.setDecimals(4)
        self.pvalue=QDoubleSpinBox(); self.pvalue.setRange(.000001,1); self.pvalue.setValue(1); self.pvalue.setDecimals(4)
        self.min_count=QSpinBox(); self.min_count.setRange(1,100000); self.min_count.setValue(3)
        self.top_n=QSpinBox(); self.top_n.setRange(1,200); self.top_n.setValue(20)
        self.simplify=QCheckBox("Simplify redundant terms (preserve originals)"); self.simplify_cutoff=QDoubleSpinBox(); self.simplify_cutoff.setRange(.1,1); self.simplify_cutoff.setValue(.7)
        form=QFormLayout(); form.addRow("Analyzed set",self.target); form.addRow("Manual selection",self.manual_rows); form.addRow("Background",self.background); form.addRow("Ontologies",ontology_row); form.addRow("Evidence",self.evidence)
        def update_manual():
            form.setRowVisible(self.manual_rows, any(combo.currentData()=="manual" for combo in (self.target,self.background)))
        self.target.currentIndexChanged.connect(update_manual)
        self.background.currentIndexChanged.connect(update_manual)
        update_manual()
        advanced=QGroupBox("5. Advanced enrichment options"); advanced.setCheckable(True); advanced.setChecked(False); advanced_layout=QFormLayout(advanced)
        advanced_layout.addRow("FDR cutoff",self.fdr); advanced_layout.addRow("p-value cutoff",self.pvalue); advanced_layout.addRow("Minimum gene count",self.min_count); advanced_layout.addRow("Top N",self.top_n); advanced_layout.addRow(self.simplify); advanced_layout.addRow("Similarity cutoff",self.simplify_cutoff)
        collapse_form(advanced,advanced_layout)
        self.explanation=QLabel("Frequency shows how many proteins have each annotation. Enrichment tests whether an annotation occurs more often than expected relative to the background. FDR reduces false positives across multiple tests."); self.explanation.setWordWrap(True)
        self.readiness=QLabel("Open a project."); self.run_button=QPushButton("Run GO analysis"); self.run_button.setEnabled(False); self.progress=QProgressBar(); self.progress.setRange(0,0); self.progress.hide()
        config=QWidget(); config_layout=QVBoxLayout(config); config_layout.addLayout(form); config_layout.addWidget(advanced); config_layout.addWidget(self.explanation); config_layout.addWidget(self.readiness); config_layout.addWidget(self.run_button); config_layout.addWidget(self.progress)
        self.source=QLabel("GO source for this run: —"); self.summary=QLabel("No results available."); self.summary.setWordWrap(True)
        self.table_picker=QComboBox(); self.table=QTableWidget(); self.detail=QPlainTextEdit(); self.detail.setReadOnly(True)
        self.export_table=QPushButton("Export current table"); self.export_workbook=QPushButton("Export workbook"); self.open_folder=QPushButton("Open GO folder")
        actions = ActionBar(); [actions.addWidget(x) for x in (self.export_table,self.export_workbook,self.open_folder)]
        results=QWidget(); rl=QVBoxLayout(results); rl.addWidget(self.source); rl.addWidget(self.summary); rl.addWidget(self.table_picker); rl.addWidget(self.table,1); rl.addWidget(self.detail); rl.addLayout(actions)
        self.graph_picker=QComboBox(); self.graph=FigurePreview("No graph available."); self.export_graph=QPushButton("Export graph")
        graphs=QWidget(); gl=QVBoxLayout(graphs); gl.addWidget(self.graph_picker); gl.addWidget(self.graph,1); gl.addWidget(self.export_graph)
        self.history=QComboBox(); history=QWidget(); hl=QVBoxLayout(history); hl.addWidget(QLabel("Runs preserved on disk")); hl.addWidget(self.history); hl.addStretch()
        self.history.activated.connect(self.load_history)
        tabs=QTabWidget(); tabs.addTab(scrollable_configuration(config, self.run_button),"Configuration"); tabs.addTab(results,"Results"); tabs.addTab(graphs,"Graphs"); tabs.addTab(history,"History")
        layout=QVBoxLayout(self); layout.addWidget(tabs)
        self.run_button.clicked.connect(self._emit_run); self.table_picker.currentIndexChanged.connect(self._load_table); self.table.currentCellChanged.connect(self._show_detail); self.graph_picker.currentIndexChanged.connect(self._show_graph)
        self.export_table.clicked.connect(lambda:self.export_table_requested.emit(str(self.table_picker.currentData() or ""))); self.export_workbook.clicked.connect(self.export_workbook_requested); self.export_graph.clicked.connect(lambda:self.export_graph_requested.emit(str(self.graph_picker.currentData() or ""))); self.open_folder.clicked.connect(self.open_folder_requested)

    def clear_results(self):
        self.outputs = None
        self.source.setText("GO source for this run: —")
        self.summary.setText("No results available.")
        self.table_picker.clear()
        self.table.setRowCount(0)
        self.detail.clear()
        self.graph_picker.clear()
        self.graph.setText("No graph available.")

    def set_project(self,project:Project|None)->None:
        self.project=project; self.target.clear(); self.background.clear(); self.history.clear()
        self.manual_rows.load_catalog(project)
        state=go_readiness(project)
        if project and state.ready:
            for key,label in available_sets(project).items(): self.target.addItem(label,key)
            for key,label in available_sets(project).items():
                if key in {"all_experiment","mapped","manual"}: self.background.addItem(label,key)
            index=self.background.findData("mapped"); self.background.setCurrentIndex(max(0,index)); self._refresh_history()
        self.readiness.setText(state.reason); self.run_button.setEnabled(state.ready)

    def _emit_run(self)->None:
        rows=self.manual_rows.source_rows()
        ontologies=[value for value,checkbox in self.ontology_checks.items() if checkbox.isChecked()]
        if not ontologies:self.readiness.setText("Select at least one ontology: BP, MF, or CC.");return
        self.run_requested.emit({"target_selection":self.target.currentData(),"background_selection":self.background.currentData(),"manual_rows":rows,"ontologies":ontologies,"evidence_filter":self.evidence.currentData(),"fdr_cutoff":self.fdr.value(),"p_cutoff":self.pvalue.value(),"min_count":self.min_count.value(),"top_n":self.top_n.value(),"simplify":self.simplify.isChecked(),"simplify_cutoff":self.simplify_cutoff.value()})

    def set_running(self,running:bool)->None:self.progress.setVisible(running);self.run_button.setEnabled(not running)

    def show_outputs(self,outputs:GOOutputs)->None:
        self.outputs=outputs;m=outputs.metadata;self.source.setText(f"GO source for this run: {m.get('organism')} | {m.get('orgdb')} {m.get('orgdb_version')} | GO.db {m.get('go_db_version')} | Evidence: {m.get('evidence_filter')}")
        significant=int(outputs.summary.get("significant_terms",pd.Series(dtype=int)).sum());self.summary.setText(f"Target: {m.get('target_count')} | Background: {m.get('background_count')} | With GO: {m.get('annotated_count')} | Without GO: {m.get('unannotated_count')} | Terms tested: {int(outputs.summary.get('terms_tested',pd.Series(dtype=int)).sum())} | Significant: {significant}")
        notes = outputs.summary.get("enrichment_note", pd.Series(dtype=str)).dropna().unique()
        if len(notes):
            self.summary.setText(self.summary.text() + "\n" + "\n".join(notes))
        self.table_picker.clear()
        for path in outputs.tables:self.table_picker.addItem(path.name,str(path))
        self.graph_picker.clear()
        for path in outputs.graphs:self.graph_picker.addItem(path.stem,str(path))
        self._refresh_history(m.get("run_id"))

    def _refresh_history(self, selected=None):
        self.history.clear()
        if self.project:
            for run_id in list_go_runs(self.project):
                metadata=self.project.root/"analyses/GO/runs"/run_id/"metadata.json"
                add_history_run(self.history,run_id,metadata,"Gene Ontology",target_key="target_name",
                                background_key="background_name",method_key="enrichment_method")
        self.history.setCurrentIndex(self.history.findData(selected) if selected else -1)

    def load_history(self, index):
        if self.project and index >= 0:
            try:
                self.show_outputs(read_go_outputs(self.project,self.history.itemData(index)))
            except (RuntimeError,ValueError) as error:
                self.summary.setText(f"Could not load frozen GO run: {error}")

    def _load_table(self)->None:
        path=self.table_picker.currentData()
        if not path:return
        frame=pd.read_csv(path).head(500);self.table.setRowCount(len(frame));self.table.setColumnCount(len(frame.columns));self.table.setHorizontalHeaderLabels(list(frame.columns))
        size_scientific_headers(self.table)
        for r,row in enumerate(frame.itertuples(index=False,name=None)):
            for c,value in enumerate(row):self.table.setItem(r,c,scientific_item(value,frame.columns[c]))

    def _show_detail(self,row:int,*_args)->None:
        if row<0:return
        headers=[self.table.horizontalHeaderItem(i).text() for i in range(self.table.columnCount())];wanted=("GO_ID","Description","GO_term","Ontology","ontology","p.adjust","Count","genes","input_id","gene_symbol","uniprot_accession")
        lines=[f"{x}: {self.table.item(row,headers.index(x)).text()}" for x in wanted if x in headers and self.table.item(row,headers.index(x))]
        if self.outputs and "input_id" in headers and self.table.item(row,headers.index("input_id")):
            protein=self.table.item(row,headers.index("input_id")).text();annotations=self.outputs.annotations
            related=annotations[annotations["input_id"].astype(str)==protein]
            if len(related): lines.append("Protein terms:\n"+"\n".join(f"{item.ontology}: {item.GO_ID} — {item.GO_term}" for item in related.itertuples()))
        self.detail.setPlainText("\n\n".join(lines))

    def _show_graph(self)->None:
        path=self.graph_picker.currentData()
        if path:self.graph.setPixmap(QPixmap(path))
