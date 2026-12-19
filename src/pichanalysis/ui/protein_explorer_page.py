from __future__ import annotations

from pathlib import Path

import pandas as pd
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QComboBox, QFileDialog, QFormLayout, QHBoxLayout, QLabel,
    QLineEdit, QPushButton, QTabWidget, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from ..core.project import Project
from ..core.protein_explorer import (BiologicalIdentity, ProteinExplorerService,
    load_navigation_state, save_navigation_state)


def _fill(table: QTableWidget, frame: pd.DataFrame) -> None:
    table.clear()
    table.setRowCount(len(frame))
    table.setColumnCount(len(frame.columns))
    table.setHorizontalHeaderLabels([str(item) for item in frame.columns])
    for row in range(len(frame)):
        for column, name in enumerate(frame.columns):
            table.setItem(row, column, QTableWidgetItem(str(frame.iloc[row, column])))
    table.setSortingEnabled(True)


class EntityCard(QWidget):
    def __init__(self, service: ProteinExplorerService, identity: BiologicalIdentity, parent=None):
        super().__init__(parent)
        self.service, self.identity = service, identity
        layout = QVBoxLayout(self)
        heading = QLabel(f"<h2>{identity.display_name}</h2><p>{identity.entity_type.replace('_', ' ').title()} · "
                         f"{identity.organism or 'Organism unavailable'} ({identity.tax_id or 'Taxonomy ID unavailable'})</p>")
        layout.addWidget(heading)
        sections = QTabWidget()
        sections.addTab(self._overview(), "Overview")
        sections.addTab(self._experimental(), "Experimental Data")
        for name in ("Localization", "Biological Functions", "Pathways", "Domains", "Complexes",
                     "Interactions", "mtDNA Evidence", "External Resources"):
            label = QLabel("Not available in this version. No information has been inferred.")
            label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            sections.addTab(label, name)
        layout.addWidget(sections)

    def _overview(self) -> QWidget:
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
            ("Identity resolution", self.identity.resolution_state or "Unavailable"))
        for label, text in fields:
            item = QLabel(text); item.setWordWrap(True); form.addRow(label + ":", item)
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
        folder = QFileDialog.getExistingDirectory(self, "Export experimental data")
        if folder:
            self.service.export(self.identity, Path(folder), presence_run=self.presence_run.currentData(),
                differential_run=self.differential_run.currentData(), comparison_run=self.comparison_run.currentData())


class ProteinExplorerPage(QWidget):
    """Project-scoped identity search and reusable entity-card entry point."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.project = None
        self.service = None
        self._identities: dict[str, BiologicalIdentity] = {}
        self._history: list[BiologicalIdentity] = []
        self._history_index = -1
        self._restoring = False
        layout = QVBoxLayout(self)
        toolbar = QHBoxLayout()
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
        self.results.setSortingEnabled(True); layout.addWidget(self.results, 1)
        self.cards = QTabWidget(); self.cards.setTabsClosable(True); layout.addWidget(self.cards, 3)
        search.clicked.connect(self.search); self.query.returnPressed.connect(self.search)
        open_button.clicked.connect(self._open_selected); self.results.cellDoubleClicked.connect(lambda *_: self._open_selected())
        self.cards.tabCloseRequested.connect(self._close_tab); self.cards.currentChanged.connect(lambda *_: self._persist())
        self.back.clicked.connect(lambda: self._move_history(-1)); self.forward.clicked.connect(lambda: self._move_history(1))
        self._update_navigation()

    def set_project(self, project: Project) -> None:
        self._restoring = True
        self.project, self.service = project, ProteinExplorerService(project)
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
            self.cards.addTab(EntityCard(self.service, identity), identity.display_name)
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
