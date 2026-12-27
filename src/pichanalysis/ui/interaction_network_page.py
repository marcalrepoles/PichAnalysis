from __future__ import annotations
from .compact_controls import ActionBar
from .analysis_layout import scrollable_configuration
from .dialog_folders import remembered_directory
from pathlib import Path
import pandas as pd
from PySide6.QtCore import QThread,Signal
from PySide6.QtGui import QBrush,QColor
from PySide6.QtWidgets import (QCheckBox,QComboBox,QFileDialog,QFormLayout,QGridLayout,QHBoxLayout,QLabel,QLineEdit,QMessageBox,QProgressBar,QPushButton,QSpinBox,QTabWidget,QTableWidget,QTableWidgetItem,QVBoxLayout,QWidget)
from ..core.interaction_network import InteractionNetworkBuilder,NetworkLimitExceeded,apply_experimental_overlay,export_network
from ..core.pathway_overlays import LAYER_TYPES,OverlaySource,discover_frozen_tables,load_frozen_table,suggested_fields
from ..core.protein_explorer import BiologicalIdentity
from .string_viewer import StringNetworkViewer

class NetworkWorker(QThread):
    succeeded=Signal(object);failed=Signal(str)
    def __init__(self,builder,seeds,sources,score):super().__init__();self.builder=builder;self.seeds=seeds;self.sources=sources;self.score=score
    def run(self):
        try:self.succeeded.emit(self.builder.build(self.seeds,sources=self.sources,min_string_score=self.score))
        except Exception as error:self.failed.emit(str(error))

class InteractionNetworkPage(QWidget):
    protein_requested=Signal(object);derived_set_requested=Signal(object)
    def __init__(self,manager):
        super().__init__();self.manager=manager;self.project=None;self.network=None;self.worker=None
        self.seeds=QLineEdit();self.seeds.setPlaceholderText("UniProt, gene, STRING or BioGRID identifiers separated by commas")
        self.string_physical=QCheckBox("STRING physical interactions");self.string_functional=QCheckBox("STRING functional associations");self.biogrid_physical=QCheckBox("BioGRID physical interactions");self.biogrid_genetic=QCheckBox("BioGRID genetic interactions")
        for box in (self.string_physical,self.string_functional,self.biogrid_physical):box.setChecked(True)
        self.score=QSpinBox();self.score.setRange(0,1000);self.score.setValue(400);self.max_nodes=QSpinBox();self.max_nodes.setRange(1,100000);self.max_nodes.setValue(500);self.max_edges=QSpinBox();self.max_edges.setRange(1,1000000);self.max_edges.setValue(2000)
        self.build=QPushButton("Build network");self.expand=QPushButton("Expand selected nodes");self.remove=QPushButton("Remove selected nodes");self.open_protein=QPushButton("Open selected protein in Protein Explorer");self.export=QPushButton("Export network package…")
        self.overlay_type=QComboBox();self.overlay_type.addItems([x for x in LAYER_TYPES if x not in {"GSEA Leading Edge","Custom Protein Set"}]);self.overlay_table=QComboBox();self.apply_overlay=QPushButton("Apply frozen node overlay")
        form=QFormLayout();form.addRow("Seed proteins",self.seeds);filters=QGridLayout()
        for index,box in enumerate((self.string_physical,self.string_functional,self.biogrid_physical,self.biogrid_genetic)):
            filters.addWidget(box,index//2,index%2)
        form.addRow("Evidence sources",filters);form.addRow("Minimum native STRING score",self.score);form.addRow("Maximum nodes",self.max_nodes);form.addRow("Maximum interactions",self.max_edges)
        overlay_row=QHBoxLayout();overlay_row.addWidget(self.overlay_type);overlay_row.addWidget(self.overlay_table);overlay_row.addWidget(self.apply_overlay);form.addRow("Experimental overlay",overlay_row)
        actions = ActionBar()
        for button in (self.expand,self.remove,self.open_protein,self.export):actions.addWidget(button)
        actions.addStretch()
        self.status=QLabel("No network loaded.");self.status.setWordWrap(True);self.viewer=StringNetworkViewer();self.details=QTableWidget()
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide()
        config=QWidget();configuration=QVBoxLayout(config);configuration.addLayout(form)
        network=QWidget();network_layout=QVBoxLayout(network)
        network_layout.addLayout(actions);network_layout.addWidget(self.viewer,1)
        self.tabs=QTabWidget()
        self.tabs.addTab(scrollable_configuration(config,self.build),"Configuration")
        self.tabs.addTab(network,"Network")
        self.tabs.addTab(self.details,"Selected evidence")
        layout=QVBoxLayout(self);layout.addWidget(self.status);layout.addWidget(self.progress);layout.addWidget(self.tabs,1)
        self.build.clicked.connect(self._build);self.expand.clicked.connect(self._expand);self.remove.clicked.connect(self._remove);self.open_protein.clicked.connect(self._open);self.export.clicked.connect(self._export);self.viewer.node_selected.connect(self._node);self.viewer.edge_selected.connect(self._edge);self.overlay_type.currentTextChanged.connect(self._refresh_overlays);self.apply_overlay.clicked.connect(self._apply_overlay)
        self.seeds.textChanged.connect(self._update_build_button)
        for box in (self.string_physical,self.string_functional,self.biogrid_physical,self.biogrid_genetic):
            box.toggled.connect(self._update_build_button)
        self._update_build_button()
    def set_project(self,project):
        self.project=project;settings=project.config.get("interaction_network_explorer",{}) if project else {}
        self.score.setValue(int(settings.get("minimum_string_score",400)));self.max_nodes.setValue(int(settings.get("max_nodes",500)));self.max_edges.setValue(int(settings.get("max_edges",2000)));self.seeds.setText(", ".join(settings.get("seeds",[])))
        selected=set(settings.get("sources",()))
        for name,box in (("string_physical",self.string_physical),("string_functional",self.string_functional),("biogrid_physical",self.biogrid_physical),("biogrid_genetic",self.biogrid_genetic)):box.setChecked(name in selected if selected else box.isChecked())
        self._refresh_overlays()
    def open_identity(self,identity):
        for key in ("uniprot_accession","gene_symbol","ncbi_gene_id","string_protein_id","biogrid_id"):
            values=identity.identifiers.get(key,())
            if values:self.seeds.setText(values[0]);break
        self.seeds.setFocus()
    def _persist(self):
        if not self.project:return
        self.project.config["interaction_network_explorer"]={"seeds":[x.strip() for x in self.seeds.text().replace(";",",").split(",") if x.strip()],"sources":list(self._sources()),"minimum_string_score":self.score.value(),"max_nodes":self.max_nodes.value(),"max_edges":self.max_edges.value(),"context":self.network.context if self.network else {}}
        self.project.save()
    def _refresh_overlays(self):
        self.overlay_table.clear()
        if self.project:
            for item in discover_frozen_tables(self.project,self.overlay_type.currentText()):self.overlay_table.addItem(f"{item['run_id']} · {Path(item['path']).name}",item)
    def _apply_overlay(self):
        item=self.overlay_table.currentData()
        if not self.network or not item:return
        fields=suggested_fields(item["columns"],self.overlay_type.currentText())
        if not fields["identifier_column"]:return self.status.setText("The selected frozen table has no supported explicit identifier column.")
        source=OverlaySource(self.overlay_type.currentText(),item["run_id"],item["project"],item["relative_path"],"explicit",context={"experiment":item["experiment"],"dataset":item["dataset"]},**fields);apply_experimental_overlay(self.network,load_frozen_table(Path(item["path"]),self.project.root),source);self._render();self._persist()
    def _sources(self):return tuple(name for name,box in (("string_physical",self.string_physical),("string_functional",self.string_functional),("biogrid_physical",self.biogrid_physical),("biogrid_genetic",self.biogrid_genetic)) if box.isChecked())
    def _builder(self):return InteractionNetworkBuilder(self.manager,self.max_nodes.value(),self.max_edges.value())
    def _update_build_button(self):
        ready=bool(self.seeds.text().strip(" ,;\t\r\n") and self._sources())
        self.build.setEnabled(ready and self.worker is None)
        if self.worker is None and self.network is None:
            self.status.setText("Ready to build the network from installed snapshots." if ready else
                                "Enter a protein identifier and select at least one evidence source.")
    def _build(self):
        if self.is_running():
            return
        seeds=[x.strip() for x in self.seeds.text().replace(";",",").split(",") if x.strip()]
        if not seeds:return self.status.setText("Enter at least one explicit protein identifier.")
        self.worker=NetworkWorker(self._builder(),seeds,self._sources(),self.score.value())
        self.worker.succeeded.connect(self._loaded)
        self.worker.failed.connect(self._failed)
        self.worker.finished.connect(self._build_finished)
        self.worker.finished.connect(self.worker.deleteLater)
        self.build.setEnabled(False)
        self.progress.show()
        self.status.setText("Loading interactions from installed snapshots…")
        self.worker.start()
    def _build_finished(self):
        self.worker=None
        self._update_build_button()
        self.progress.hide()
    def _loaded(self,network):self.network=network;self._render();self._persist();self.status.setText(f"{len(network.nodes)} nodes and {len(network.edges)} unique interacting pairs. Individual evidence records remain separate.")
    def _failed(self,message):self.status.setText(message);QMessageBox.warning(self,"Network construction failed",message)
    def _outputs(self):
        nodes=[]
        for node in self.network.nodes.values():nodes.append({"string_protein_id":node.node_id,"gene_symbol":node.label,"uniprot_accession":node.identifiers.get("uniprot",node.identifiers.get("input","")),"preferred_name":node.label,"hop_level":0 if "seed" in node.roles else 1})
        edges=[{"protein_a":edge.node_a,"protein_b":edge.node_b,"combined_score":max([int(e.score) for e in edge.evidence if str(e.score).isdigit()] or [0])} for edge in self.network.edges.values()]
        node_frame=pd.DataFrame(nodes);edge_frame=pd.DataFrame(edges,columns=("protein_a","protein_b","combined_score"));metrics=pd.DataFrame({"string_protein_id":node_frame.string_protein_id,"component_id":0})
        empty=pd.DataFrame(columns=["string_protein_id"]);return {"metadata":{"network_type":"evidence-preserving","combined_score_threshold":self.score.value(),"max_hop":1},"tables":{"expanded_nodes":node_frame,"expanded_edges":edge_frame,"node_metrics":metrics,"hubs":empty,"seeds":node_frame[node_frame.hop_level.eq(0)],"common_direct_neighbors":empty}}
    def _render(self):
        self.tabs.setCurrentIndex(1)
        self.viewer.load_outputs(self._outputs())
        for node_id,item in self.viewer.node_items.items():
            states=list(self.network.nodes[node_id].experimental.values())
            if not states:continue
            status="; ".join(str(x.get("status","")) for x in states).casefold();classification="; ".join(str(x.get("classification","")) for x in states).casefold()
            color="#f59e0b" if "mixed" in status else "#ffffff" if "not tested" in status else "#9ca3af" if "no information" in status else "#dc2626" if any(x in classification for x in ("up","increase")) else "#2563eb" if any(x in classification for x in ("down","decrease")) else "#16a34a"
            item.setBrush(QBrush(QColor(color)));item.setToolTip("\n".join(f"{kind}: {state.get('status')} | {state.get('classification','')}" for kind,state in self.network.nodes[node_id].experimental.items()))
    def _selected(self):return [key for key,item in self.viewer.node_items.items() if item.isSelected()]
    def _expand(self):
        if not self.network:return
        try:self._builder().expand(self.network,self._selected(),self._sources(),self.score.value());self._render()
        except Exception as error:self._failed(str(error))
    def _remove(self):
        if not self.network:return
        selected=set(self._selected());self.network.nodes={k:v for k,v in self.network.nodes.items() if k not in selected};self.network.edges={k:v for k,v in self.network.edges.items() if v.node_a not in selected and v.node_b not in selected};self._render()
    def _node(self,node_id):
        node=self.network.nodes.get(node_id);self._fill([("Node",node_id),("Taxonomy",node.tax_id),("Roles","; ".join(sorted(node.roles))),("Identifiers",str(node.identifiers)),("Experimental state",str(node.experimental))] if node else [])
    def _edge(self,a,b):
        edge=self.network.edges.get(self.network.edge_key(a,b));self._fill([(e.source,e.interaction_type+" | "+e.method+" | "+e.publication+" | native score "+e.score) for e in edge.evidence] if edge else [])
    def _fill(self,rows):
        self.details.setColumnCount(2);self.details.setHorizontalHeaderLabels(("Field","Value"));self.details.setRowCount(len(rows))
        for r,values in enumerate(rows):
            for c,value in enumerate(values):self.details.setItem(r,c,QTableWidgetItem(str(value)))
    def _open(self):
        selected=self._selected()
        if not selected:return
        node=self.network.nodes[selected[0]];identifier=node.identifiers.get("uniprot") or node.identifiers.get("input") or node.node_id
        self.protein_requested.emit(BiologicalIdentity(f"network|{node.tax_id}|{identifier}","protein","Interaction-network node",node.tax_id,"",node.node_id,"Interaction Network",{"uniprot_accession":(identifier,)},"Installed interaction snapshots",context={"network":self.network.context}))
    def _export(self):
        if not self.network:return
        folder=remembered_directory(self,"table_export","Choose a new network export folder")
        if folder:
            destination=Path(folder)/"interaction_network_export";export_network(self.network,destination);self.viewer.export_image(destination/"network.png")
    def is_running(self):return bool(self.worker and self.worker.isRunning())
