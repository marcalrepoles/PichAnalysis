"""Search existing experimental entries without rewriting their identifiers."""
import pandas as pd
from .compact_controls import ActionBar
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QAbstractItemView, QDialog, QHBoxLayout, QLabel, QLineEdit, QListWidget, QListWidgetItem,
    QPushButton, QVBoxLayout, QWidget,
)


class ProteinSelection(QWidget):
    itemSelectionChanged = Signal()

    def __init__(self):
        super().__init__()
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search protein identifiers or names")
        self.items = QListWidget()
        self.items.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection)
        self.count_label = QLabel()
        clear = QPushButton("Clear selection")
        clear.clicked.connect(self.items.clearSelection)
        review = QPushButton("Review selection…")
        review.clicked.connect(self._review_selection)
        row = QHBoxLayout()
        row.addWidget(self.count_label, 1)
        row.addWidget(clear)
        row.addWidget(review)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.search)
        layout.addWidget(self.items)
        layout.addLayout(row)
        self.search.textChanged.connect(self._apply_search)
        self.items.itemSelectionChanged.connect(self._update_count)
        self.items.itemSelectionChanged.connect(self.itemSelectionChanged)
        self._update_count()

    def _review_selection(self):
        dialog=QDialog(self)
        dialog.setWindowTitle("Selected proteins")
        layout=QVBoxLayout(dialog)
        review=QListWidget()
        review.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        selected=self.selectedItems()
        for index,source in enumerate(selected):
            item=QListWidgetItem(source.text())
            item.setData(Qt.ItemDataRole.UserRole,index)
            review.addItem(item)
        layout.addWidget(review)
        actions = ActionBar()
        remove=QPushButton("Remove selected")
        done=QPushButton("Done")
        def remove_selected():
            for item in review.selectedItems():
                selected[item.data(Qt.ItemDataRole.UserRole)].setSelected(False)
                review.takeItem(review.row(item))
        remove.clicked.connect(remove_selected)
        done.clicked.connect(dialog.accept)
        actions.addWidget(remove)
        actions.addWidget(done)
        actions.addStretch()
        layout.addLayout(actions)
        dialog.exec()

    def _apply_search(self):
        terms = self.search.text().casefold().split()
        for index in range(self.items.count()):
            item = self.items.item(index)
            item.setHidden(not all(term in item.text().casefold() for term in terms))
        self._update_count()

    def _update_count(self):
        self._selected_count = len(self.selectedItems())
        self.count_label.setText(f"{self._selected_count} selected / {self.items.count()} available")

    def selectedItems(self):
        return [item for index in range(self.items.count()) if (item := self.items.item(index)).isSelected()]

    def setSelectionMode(self, mode):
        self.items.setSelectionMode(mode)

    def clearSelection(self):
        self.items.clearSelection()

    def count(self):
        return self.items.count()

    def item(self, index):
        return self.items.item(index)

    def source_rows(self):
        return [int(item.data(Qt.ItemDataRole.UserRole)) for item in self.selectedItems()]

    def set_source_rows(self, rows):
        wanted = set(rows)
        self.clearSelection()
        for index in range(self.count()):
            item = self.item(index)
            if item.data(Qt.ItemDataRole.UserRole) in wanted:
                item.setSelected(True)
        return set(self.source_rows())

    def load_catalog(self, project):
        self.clear()
        if not project:
            return
        path = project.root / "mapping/tables/protein_catalog.csv"
        if not path.is_file():
            return
        catalog = pd.read_csv(path, dtype=str, keep_default_na=False)
        columns = ("gene_symbol", "uniprot_accession", "ncbi_gene_id", "protein_name", "original_id", "mapping_status")
        if "source_row" not in catalog:
            return
        for source, group in catalog.groupby("source_row", sort=False):
            if not source.isdecimal():
                continue
            values = [", ".join(dict.fromkeys(v for v in group[field] if v))
                      for field in columns if field in group]
            item = QListWidgetItem(" | ".join([*(value for value in values if value), f"Row {source}"]))
            item.setData(Qt.ItemDataRole.UserRole, int(source))
            self.addItem(item)

    def addItem(self, item):
        self.items.addItem(item)
        terms = self.search.text().casefold().split()
        item.setHidden(not all(term in item.text().casefold() for term in terms))
        self.count_label.setText(f"{self._selected_count} selected / {self.items.count()} available")

    def clear(self):
        self.items.clear()
        self.search.clear()
        self._update_count()
