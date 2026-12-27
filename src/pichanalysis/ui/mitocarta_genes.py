"""Search and browse documented MitoCarta locations in one frozen run."""
import re

import pandas as pd
from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap
from PySide6.QtWidgets import (
    QComboBox, QFormLayout, QGraphicsScene, QGraphicsView, QGroupBox, QLabel, QLineEdit,
    QPushButton, QSizePolicy, QSplitter, QTableWidget, QVBoxLayout, QWidget,
)

from ..core.mitocarta_analysis import mitocarta_target_genes
from .compact_controls import ActionBar
from .scientific_table import scientific_item, size_scientific_headers


REGIONS = (
    ("Outer mitochondrial membrane", {"mom", "outer membrane", "outer mitochondrial membrane"}),
    ("Intermembrane space", {"ims", "intermembrane space"}),
    ("Inner mitochondrial membrane", {"mim", "inner membrane", "inner mitochondrial membrane"}),
    ("Matrix", {"matrix", "mitochondrial matrix"}),
)
REGION_NAMES = ("MOM", "IMS", "MIM", "Matrix")
REGION_COLORS = ("#31568b", "#b4e0ed", "#7b4a91", "#f6cc81")


class MitochondrionDiagram(QGraphicsView):
    region_clicked = Signal(int)

    def __init__(self):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setSceneRect(0, 0, 320, 185)
        self.setRenderHint(QPainter.RenderHint.Antialiasing)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Expanding)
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
        self.highlight(None)

    def highlight(self, selected):
        for index, (item, color) in enumerate(zip(self.regions, REGION_COLORS)):
            item.setBrush(QColor(color))
            item.setOpacity(1 if selected is None or index == selected else .30)
            item.setCursor(Qt.CursorShape.PointingHandCursor)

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
    genes = mitocarta_target_genes(outputs).drop_duplicates("canonical_gene_key")
    for gene in genes.itertuples(index=False):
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
        self._locations = {}
        self._region_choices = {}
        self.project = None
        self.search = QLineEdit(placeholderText="Search gene, accession, name or annotation")
        self.compartment = QComboBox()
        self.pathway = QComboBox()
        filters = QFormLayout()
        filters.addRow("Search", self.search)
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
        pane.setContentsMargins(8, 12, 8, 8)
        pane.setSpacing(4)
        self.diagram = MitochondrionDiagram()
        self.diagram.region_clicked.connect(self._select_region)
        pane.addWidget(self.diagram, 1)
        legend = ActionBar()
        self.regions = []
        for index, (title, aliases) in enumerate(REGIONS):
            button = QPushButton(REGION_NAMES[index])
            swatch = QPixmap(14, 14)
            swatch.fill(QColor(REGION_COLORS[index]))
            button.setIcon(QIcon(swatch))
            button.setCheckable(True)
            button.setToolTip(title)
            button.setAccessibleName(title)
            button.clicked.connect(lambda checked=False, region=index: self._select_region(region))
            legend.addWidget(button)
            self.regions.append((button, aliases))
        pane.addLayout(legend)
        self.all_proteins = QPushButton("Show all")
        self.all_proteins.setToolTip("Show all MitoCarta proteins in the frozen target")
        self.all_proteins.clicked.connect(self._reset_filters)
        compartment_controls = ActionBar()
        compartment_controls.addWidget(self.all_proteins)
        compartment_controls.addWidget(self.compartment)
        self.compartment.setAccessibleName("Subcompartment filter")
        pane.addLayout(compartment_controls)
        self.counts = QLabel()
        self.counts.setWordWrap(True)
        pane.addWidget(self.counts)
        self.unplaced = QLabel()
        self.unplaced.setWordWrap(True)
        pane.addWidget(self.unplaced)
        note = QLabel("Annotated locations only. A gene can have several compartment annotations.")
        note.setWordWrap(True)
        pane.addWidget(note)
        layout = QVBoxLayout(self)
        self.protein_panel = QWidget()
        protein_layout = QVBoxLayout(self.protein_panel)
        protein_layout.setContentsMargins(0, 0, 0, 0)
        protein_layout.addLayout(filters)
        protein_layout.addWidget(self.table, 1)
        protein_layout.addWidget(self.details)
        protein_layout.addWidget(self.open_protein, 0, Qt.AlignmentFlag.AlignLeft)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.addWidget(schematic)
        self.splitter.addWidget(self.protein_panel)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.setStretchFactor(0, 3)
        self.splitter.setStretchFactor(1, 2)
        self.toggle_proteins = QPushButton("Hide table")
        self.toggle_proteins.setToolTip("Show or hide the MitoCarta protein table")
        self.toggle_proteins.setCheckable(True)
        self.toggle_proteins.setChecked(True)
        self.toggle_proteins.toggled.connect(self.protein_panel.setVisible)
        self.toggle_proteins.toggled.connect(
            lambda shown: self.toggle_proteins.setText("Hide table" if shown else "Show table"))
        legend.addWidget(self.toggle_proteins)
        layout.addWidget(self.splitter, 1)
        self.search.textChanged.connect(self.refresh)
        self.compartment.currentIndexChanged.connect(self._select_compartment)
        self.pathway.currentIndexChanged.connect(self.refresh)
        self.table.currentCellChanged.connect(self._select_gene)
        self.table.cellDoubleClicked.connect(lambda row, column: self._open_protein())
        self._select_gene()
        for combo,name in ((self.compartment,"compartment"),(self.pathway,"pathway")):
            combo.activated.connect(lambda _index,c=combo,n=name:self._save_filter(c,n))
        self.set_outputs(None)

    def _key(self, name):
        identity = self.project.config.get("experiment", {}).get("id") if self.project else None
        return f"analysis_session/{identity}/mitocarta/genes/{name}" if identity else None

    def _save_filter(self, combo, name):
        key=self._key(name)
        if key:
            QSettings("PichAnalysis","PichAnalysis").setValue(key,combo.currentData() or "")

    def set_outputs(self, outputs):
        self.records = documented_genes(outputs) if outputs else []
        categories = {location for row in self.records for location in row["Subcompartments"]}
        other = set(categories)
        self._locations.clear()
        self._region_choices.clear()
        self.compartment.blockSignals(True)
        self.compartment.clear()
        self.compartment.addItem("All compartments", "")
        for index, (title, aliases) in enumerate(REGIONS):
            sources = {value for value in categories if self._normalized(value) in aliases}
            key = next(iter(sources)) if len(sources) == 1 else f"region:{index}"
            self._locations[key] = sources
            self._region_choices[index] = key
            other.difference_update(sources)
            self.compartment.addItem(title, key)
        for value in sorted(other, key=str.casefold):
            self._locations[value] = {value}
            self.compartment.addItem(value, value)
        self.unplaced.setText("Other recorded categories: " + ", ".join(sorted(other, key=str.casefold))
                              if other else "No other compartment categories recorded.")
        preference = self._key("compartment")
        if preference:
            self.select_compartment(QSettings("PichAnalysis","PichAnalysis").value(preference,"",type=str))
        self.compartment.blockSignals(False)

        self.pathway.blockSignals(True)
        self.pathway.clear()
        self.pathway.addItem("All MitoPathways", "")
        for value in sorted({term for row in self.records for term in row["MitoPathways"]}):
            self.pathway.addItem(value, value)
        preference = self._key("pathway")
        if preference:
            stored = QSettings("PichAnalysis","PichAnalysis").value(preference,"",type=str)
            self.pathway.setCurrentIndex(max(0,self.pathway.findData(stored)))
        self.pathway.blockSignals(False)
        self.refresh()

    @staticmethod
    def _normalized(value):
        return re.sub(r"[^a-z0-9 ]", "", value.casefold()).strip()

    def select_compartment(self, value):
        for key, sources in self._locations.items():
            if value in sources:
                value = key
                break
        index = self.compartment.findData(value)
        if index >= 0:
            self.compartment.setCurrentIndex(index)

    def _select_region(self, index):
        self.select_compartment(self._region_choices[index])
        self._save_filter(self.compartment,"compartment")
        self._update_highlight()

    def _reset_filters(self):
        self.search.clear()
        self.pathway.setCurrentIndex(0)
        self.compartment.setCurrentIndex(0)
        self._save_filter(self.compartment,"compartment")
        self._save_filter(self.pathway,"pathway")

    def _select_compartment(self):
        self.compartment_selected.emit(self.compartment.currentData() or "")
        self.refresh()

    def refresh(self):
        terms = self.search.text().casefold().split()
        compartment, pathway = self.compartment.currentData(), self.pathway.currentData()
        sources = self._locations.get(compartment, set())
        matching_compartment = [row for row in self.records
                                if not compartment or sources.intersection(row["Subcompartments"])]
        self.visible_records = [row for row in matching_compartment
                                if (not pathway or pathway in row["MitoPathways"])
                                and all(term in str(row).casefold() for term in terms)]
        total = len(self.records)
        count = len(matching_compartment)
        label = self.compartment.currentText()
        if total:
            self.counts.setText(f"{label}: {count:,} of {total:,} unique MitoCarta genes in the frozen target "
                                f"({count / total:.1%}). Showing {len(self.visible_records):,} in the table.")
        else:
            self.counts.setText("No frozen MitoCarta target genes are available for this view.")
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
        self._update_highlight(locations)
        self.details.setText(f"{record['Gene symbol']} | {', '.join(locations) or 'No compartment recorded in this run'}"
                             if record else "")
        self.details.setVisible(record is not None)
        self.open_protein.setVisible(record is not None)
        self.selected.emit(record["key"] if record else "")

    def _update_highlight(self, locations=None):
        if locations is None:
            row = self.table.currentRow()
            locations = self.visible_records[row]["Subcompartments"] if row >= 0 else ()
        active = self.compartment.currentData()
        selected = next((index for index, key in self._region_choices.items() if key == active), None)
        documented = {self._normalized(value) for value in locations}
        self.diagram.highlight(selected)
        for index, (button, aliases) in enumerate(self.regions):
            button.setChecked(index == selected)
            button.setText(("✓ " if aliases & documented else "") + REGION_NAMES[index])

    def _open_protein(self):
        index = self.table.currentRow()
        if 0 <= index < len(self.visible_records):
            row = self.visible_records[index]
            record = {"gene_symbol": row["Gene symbol"],
                      "ncbi_gene_id": scientific_item(row["NCBI Gene ID"], "NCBI Gene ID").text(),
                      "protein_name": row.get("Protein name", ""),
                      "record_type": "MitoCarta target gene"}
            accession = row.get("UniProt", "")
            if accession and not re.search(r"[;,\s]", accession):
                record["uniprot_accession"] = accession
            self.protein_requested.emit(record)
