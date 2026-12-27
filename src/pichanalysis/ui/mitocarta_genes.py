"""Search and browse documented MitoCarta locations in one frozen run."""
import re

import pandas as pd
from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import (
    QComboBox, QFormLayout, QGraphicsScene, QGraphicsView, QGroupBox, QLabel, QLineEdit,
    QPushButton, QSplitter, QTableWidget, QVBoxLayout, QWidget,
)

from ..core.mitocarta_analysis import mitocarta_target_genes
from .scientific_table import scientific_item, size_scientific_headers


REGIONS = (
    ("Outer mitochondrial membrane", {"mom", "outer membrane", "outer mitochondrial membrane"}),
    ("Intermembrane space", {"ims", "intermembrane space"}),
    ("Inner mitochondrial membrane", {"mim", "inner membrane", "inner mitochondrial membrane"}),
    ("Matrix", {"matrix", "mitochondrial matrix"}),
)


class MitochondrionDiagram(QGraphicsView):
    region_clicked = Signal(int)

    def __init__(self):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setSceneRect(0, 0, 320, 185)
        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setMinimumHeight(135)
        outer, space, membrane = (QPainterPath() for _ in range(3))
        outer.addRoundedRect(8, 18, 304, 149, 75, 75)
        space.addRoundedRect(18, 28, 284, 129, 65, 65)
        membrane.addRoundedRect(35, 43, 250, 99, 50, 50)
        matrix = QPainterPath()
        matrix.moveTo(81, 51)
        for x in (98, 149, 200):
            matrix.lineTo(x, 51)
            matrix.cubicTo(x+10, 51, x+4, 112, x+17, 112)
            matrix.cubicTo(x+30, 112, x+25, 51, x+36, 51)
        matrix.lineTo(234, 51)
        matrix.cubicTo(293, 51, 293, 134, 234, 134)
        matrix.lineTo(81, 134)
        matrix.cubicTo(28, 134, 28, 51, 81, 51)
        matrix.closeSubpath()
        self.regions = []
        for index, path in enumerate((outer, space, membrane, matrix)):
            item = self.scene().addPath(path, QPen(Qt.PenStyle.NoPen))
            item.setData(0, index)
            item.setToolTip(REGIONS[index][0])
            self.regions.append(item)
        self.highlight(set(), set(), set())

    def highlight(self, selected, documented, available):
        colors = ("#67538b", "#e3d8f4", "#9974b5", "#f9e7c5")
        for index, (item, color) in enumerate(zip(self.regions, colors)):
            item.setBrush(QColor("#d16016" if index in selected else
                                 "#3ea89f" if index in documented else color))
            item.setCursor(Qt.CursorShape.PointingHandCursor if index in available
                           else Qt.CursorShape.ArrowCursor)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.fitInView(self.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio)

    def mouseReleaseEvent(self, event):
        item = self.itemAt(event.position().toPoint())
        if item is not None and event.button() == Qt.MouseButton.LeftButton:
            self.region_clicked.emit(item.data(0))
        super().mouseReleaseEvent(event)


def documented_genes(outputs):
    def terms_by_symbol(frame, key):
        terms = {}
        if not {key, "Genes"}.issubset(frame.columns):
            return terms
        for term, genes in frame[[key, "Genes"]].fillna("").itertuples(index=False, name=None):
            for gene in str(genes).split(";"):
                if gene.strip():
                    terms.setdefault(gene.strip(), set()).add(str(term))
        return terms

    locations = terms_by_symbol(outputs.subcompartment_frequency, "Subcompartment")
    pathways = terms_by_symbol(outputs.pathway_frequency, "MitoPathway")
    annotations = {}
    for key, group in outputs.mapping.groupby("canonical_gene_key"):
        annotations[str(key)] = {
            field: "; ".join(sorted({str(value) for column in aliases if column in group
                                     for value in group[column].dropna() if str(value).strip()}))
            for field, aliases in {"UniProt": ("uniprot_accession", "UniProt_accession"),
                                   "Protein name": ("protein_name", "Protein_name")}.items()
        }
    records = []
    for gene in mitocarta_target_genes(outputs).itertuples(index=False):
        key = str(gene.canonical_gene_key)
        symbol = str(gene.gene_symbol)
        records.append({"Gene symbol": symbol, **annotations.get(key, {}),
                        "NCBI Gene ID": "" if pd.isna(gene.ncbi_gene_id) else str(gene.ncbi_gene_id),
                        "Subcompartments": sorted(locations.get(symbol, ())),
                        "MitoPathways": sorted(pathways.get(symbol, ())), "key": key})
    return records


class MitoCartaGenes(QWidget):
    selected = Signal(str)
    compartment_selected = Signal(str)
    protein_requested = Signal(dict)
    columns = ("Gene symbol", "UniProt", "NCBI Gene ID", "Protein name", "Subcompartments", "MitoPathways")

    def __init__(self):
        super().__init__()
        self.records = []
        self.visible_records = []
        self.project = None
        self.search = QLineEdit(placeholderText="Search gene, accession, name or annotation")
        self.compartment = QComboBox()
        self.pathway = QComboBox()
        filters = QFormLayout()
        filters.addRow("Search", self.search)
        filters.addRow("Subcompartment", self.compartment)
        filters.addRow("MitoPathway", self.pathway)
        self.table = QTableWidget(0, len(self.columns))
        self.table.setHorizontalHeaderLabels(self.columns)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.details = QLabel("Select a gene.")
        self.details.setWordWrap(True)
        self.open_protein = QPushButton("Open in Protein Explorer")
        self.open_protein.setEnabled(False)
        self.open_protein.clicked.connect(self._open_protein)
        schematic = QGroupBox("MitoCarta documented compartments")
        pane = QVBoxLayout(schematic)
        self.diagram = MitochondrionDiagram()
        self.diagram.region_clicked.connect(lambda index: self._select_region(REGIONS[index][1]))
        pane.addWidget(self.diagram, 1)
        self.unplaced = QLabel("Generic and unknown categories are listed separately in the filter.")
        self.unplaced.setWordWrap(True)
        pane.addWidget(self.unplaced)
        note = QLabel("Reference annotations only. This schematic does not show experimental localization.")
        note.setWordWrap(True)
        pane.addWidget(note)
        layout = QVBoxLayout(self)
        layout.addLayout(filters)
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.table)
        body.addWidget(schematic)
        body.setStretchFactor(0, 3)
        body.setStretchFactor(1, 1)
        layout.addWidget(body, 1)
        layout.addWidget(self.details)
        layout.addWidget(self.open_protein, 0, Qt.AlignmentFlag.AlignLeft)
        self.search.textChanged.connect(self.refresh)
        self.compartment.currentIndexChanged.connect(self._select_compartment)
        self.pathway.currentIndexChanged.connect(self.refresh)
        self.table.currentCellChanged.connect(self._select_gene)
        self.table.cellDoubleClicked.connect(lambda row, column: self._open_protein())
        self._select_gene()
        for combo,name in ((self.compartment,"compartment"),(self.pathway,"pathway")):
            combo.activated.connect(lambda _index,c=combo,n=name:self._save_filter(c,n))

    def _key(self, name):
        identity = self.project.config.get("experiment", {}).get("id") if self.project else None
        return f"analysis_session/{identity}/mitocarta/genes/{name}" if identity else None

    def _save_filter(self, combo, name):
        key=self._key(name)
        if key:
            QSettings("PichAnalysis","PichAnalysis").setValue(key,combo.currentData() or "")

    def set_outputs(self, outputs):
        self.records = documented_genes(outputs) if outputs else []
        for combo, field, name in ((self.compartment, "Subcompartments","compartment"), (self.pathway, "MitoPathways","pathway")):
            combo.blockSignals(True)
            combo.clear()
            combo.addItem("All", "")
            for value in sorted({term for record in self.records for term in record[field]}):
                combo.addItem(value, value)
            key=self._key(name)
            if key:
                stored=QSettings("PichAnalysis","PichAnalysis").value(key,"",type=str)
                combo.setCurrentIndex(max(0,combo.findData(stored)))
            combo.blockSignals(False)
        self.refresh()

    @staticmethod
    def _normalized(value):
        return re.sub(r"[^a-z0-9 ]", "", value.casefold()).strip()

    def _select_region(self, aliases):
        matches = [index for index in range(1, self.compartment.count())
                   if self._normalized(self.compartment.itemData(index)) in aliases]
        if len(matches) == 1:
            self.compartment.setCurrentIndex(matches[0])
            self._save_filter(self.compartment,"compartment")
        elif matches:
            self.compartment.showPopup()

    def _select_compartment(self):
        if self.compartment.currentData():
            self.compartment_selected.emit(self.compartment.currentData())
        self.refresh()

    def refresh(self):
        terms = self.search.text().casefold().split()
        compartment, pathway = self.compartment.currentData(), self.pathway.currentData()
        self.visible_records = [row for row in self.records
                                if (not compartment or compartment in row["Subcompartments"])
                                and (not pathway or pathway in row["MitoPathways"])
                                and all(term in str(row).casefold() for term in terms)]
        self.table.blockSignals(True)
        self.table.clearContents()
        self.table.setRowCount(len(self.visible_records))
        for r, row in enumerate(self.visible_records):
            for c, field in enumerate(self.columns):
                value = row.get(field, "")
                self.table.setItem(r, c, scientific_item("; ".join(value) if isinstance(value, list) else value, field))
        self.table.clearSelection()
        self.table.setCurrentCell(-1,-1)
        size_scientific_headers(self.table)
        self.table.blockSignals(False)
        self._select_gene()

    def _select_gene(self, *_):
        index = self.table.currentRow()
        record = self.visible_records[index] if 0 <= index < len(self.visible_records) else None
        self.open_protein.setEnabled(record is not None)
        locations = record["Subcompartments"] if record else []
        documented = {self._normalized(value) for value in locations}
        source_categories = {value for item in self.records for value in item["Subcompartments"]}
        available = {self._normalized(value) for value in source_categories}
        active = self._normalized(self.compartment.currentData() or "")
        self.diagram.highlight(
            {i for i, (_, aliases) in enumerate(REGIONS) if active in aliases},
            {i for i, (_, aliases) in enumerate(REGIONS) if aliases & documented},
            {i for i, (_, aliases) in enumerate(REGIONS) if aliases & available},
        )
        anatomical = set().union(*(aliases for _, aliases in REGIONS))
        other = sorted(value for value in source_categories if self._normalized(value) not in anatomical)
        self.unplaced.setText("Other documented categories: " + ", ".join(other) if other else
                              "No generic or unknown category is recorded in this run.")
        self.details.setText(f"{record['Gene symbol']} | {', '.join(locations) or 'No compartment recorded in this run'}"
                             if record else "")
        self.details.setVisible(record is not None)
        self.open_protein.setVisible(record is not None)
        self.selected.emit(record["key"] if record else "")

    def _open_protein(self):
        index = self.table.currentRow()
        if 0 <= index < len(self.visible_records):
            row = self.visible_records[index]
            self.protein_requested.emit({"gene_symbol": row["Gene symbol"],
                                         "ncbi_gene_id": row["NCBI Gene ID"],
                                         "protein_name": row.get("Protein name", "")})
