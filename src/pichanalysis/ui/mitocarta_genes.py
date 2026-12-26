"""Search and browse documented MitoCarta locations in one frozen run."""
import re

import pandas as pd
from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QFormLayout, QGroupBox, QHBoxLayout, QLabel, QLineEdit,
    QPushButton, QScrollArea, QSplitter, QTableWidget, QVBoxLayout, QWidget,
)

from ..core.mitocarta_analysis import mitocarta_target_genes
from .scientific_table import scientific_item, size_scientific_headers


REGIONS = (
    ("Outer mitochondrial membrane", {"mom", "outer membrane", "outer mitochondrial membrane"}),
    ("Intermembrane space", {"ims", "intermembrane space"}),
    ("Inner mitochondrial membrane", {"mim", "inner membrane", "inner mitochondrial membrane"}),
    ("Matrix", {"matrix", "mitochondrial matrix"}),
)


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
        self.regions = []
        schematic = QGroupBox("MitoCarta documented compartments")
        pane = QVBoxLayout(schematic)
        nested = pane
        for title, aliases in REGIONS:
            region = QGroupBox()
            nested.addWidget(region)
            nested = QVBoxLayout(region)
            button = QPushButton(title)
            button.clicked.connect(lambda _=False, values=aliases: self._select_region(values))
            self.regions.append((button, aliases))
            nested.addWidget(button)
        self.unplaced = QLabel("Generic and unknown categories are listed separately in the filter.")
        self.unplaced.setWordWrap(True)
        pane.addWidget(self.unplaced)
        note = QLabel("Reference annotations only. This schematic does not show experimental localization.")
        note.setWordWrap(True)
        pane.addWidget(note)
        pane.addStretch()
        layout = QVBoxLayout(self)
        layout.addLayout(filters)
        body = QSplitter(Qt.Orientation.Horizontal)
        body.addWidget(self.table)
        diagram = QScrollArea()
        diagram.setWidgetResizable(True)
        diagram.setWidget(schematic)
        body.addWidget(diagram)
        body.setStretchFactor(0, 3)
        body.setStretchFactor(1, 1)
        layout.addWidget(body, 1)
        layout.addWidget(self.details)
        layout.addWidget(self.open_protein, 0, Qt.AlignmentFlag.AlignLeft)
        self.search.textChanged.connect(self.refresh)
        self.compartment.currentIndexChanged.connect(self._select_compartment)
        self.pathway.currentIndexChanged.connect(self.refresh)
        self.table.currentCellChanged.connect(self._select_gene)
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
        for (button, aliases), (title, _) in zip(self.regions, REGIONS):
            button.setText(f"✓ {title}" if aliases & documented else title)
            button.setEnabled(len(aliases & available) == 1)
        anatomical = set().union(*(aliases for _, aliases in REGIONS))
        other = sorted(value for value in source_categories if self._normalized(value) not in anatomical)
        self.unplaced.setText("Other documented categories: " + ", ".join(other) if other else
                              "No generic or unknown category is recorded in this run.")
        self.details.setText(f"{record['Gene symbol']} | {', '.join(locations) or 'No compartment recorded in this run'}"
                             if record else "Select a gene.")
        if record:
            self.selected.emit(record["key"])

    def _open_protein(self):
        index = self.table.currentRow()
        if 0 <= index < len(self.visible_records):
            row = self.visible_records[index]
            self.protein_requested.emit({"gene_symbol": row["Gene symbol"],
                                         "ncbi_gene_id": row["NCBI Gene ID"],
                                         "protein_name": row.get("Protein name", "")})
