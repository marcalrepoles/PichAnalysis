"""Display scientific values without rounding the stored results."""
import math
import re

import pandas as pd
from PySide6.QtWidgets import QHeaderView, QTableWidgetItem


def _header_label(label):
    if "_" not in label:
        return label
    canonical = {"id": "ID", "ncbi": "NCBI", "uniprot": "UniProt", "fdr": "FDR",
                 "go": "GO", "kegg": "KEGG", "pfam": "Pfam", "interpro": "InterPro",
                 "mtdna": "mtDNA", "p": "p"}
    return " ".join(canonical.get(part.lower(), part.capitalize()) for part in label.split("_"))


class ScientificHeader(QHeaderView):
    """Localize the header presentation while retaining lookup and export keys."""

    def initStyleOptionForIndex(self, option, index):
        super().initStyleOptionForIndex(option, index)
        option.text = _header_label(option.text)


def scientific_item(value, column_name):
    raw = "" if pd.isna(value) else str(value)
    shown = raw
    key = str(column_name).strip().lower().replace(" ", "_")
    probability = key in {"fdr", "pvalue", "p_value", "p.adjust", "p_adjust", "adjusted_p_value", "p.value", "adj.p.val"}
    fraction = "fraction" in key or key in {"generatio", "bgratio", "proteinratio"}
    if key in {"ncbi_gene_id", "ncbi_gene"} and re.fullmatch(r"[0-9]+\.0+", raw):
        shown = raw.split(".")[0]
    elif raw in {"True", "False"} and pd.api.types.is_bool(value):
        shown = "Yes" if raw == "True" else "No"
    elif raw and (probability or fraction):
        try:
            number = float(raw)
            if math.isfinite(number):
                shown = format(number, ".3g" if probability else ".4g")
        except ValueError:
            pass
    item = QTableWidgetItem(shown)
    item.setToolTip(raw)
    return item


def size_scientific_headers(table):
    header = table.horizontalHeader()
    if not isinstance(header, ScientificHeader):
        section, order = header.sortIndicatorSection(), header.sortIndicatorOrder()
        header = ScientificHeader(header.orientation(), table)
        table.setHorizontalHeader(header)
        header.setSortIndicator(section, order)
    header.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
    header.setStretchLastSection(False)
    for column in range(table.columnCount()):
        item = table.horizontalHeaderItem(column)
        if item:
            label = item.text()
            item.setToolTip(label)
            width = min(340, header.fontMetrics().horizontalAdvance(_header_label(label)) + 28)
            if label.lower().replace(" ", "_") in {
                "name", "description", "pathway", "pathway_name", "protein_name", "complex_name",
            }:
                width = max(width, 210)
            for row in range(min(table.rowCount(), 12)):
                cell = table.item(row, column)
                if cell:
                    if not cell.toolTip():
                        cell.setToolTip(cell.text())
                    width = max(width, min(320, header.fontMetrics().horizontalAdvance(cell.text()) + 22))
            if table.columnWidth(column) < width:
                table.setColumnWidth(column, width)
    first = table.horizontalHeaderItem(0)
    if table.columnCount() == 2 and first and first.text().casefold() == "metric":
        table.setColumnWidth(0, max(270, table.columnWidth(0)))
        header.setStretchLastSection(True)
    else:
        candidates = {"name", "protein_name", "gene_symbol", "pathway", "pathway_name", "description"}
        preferred = next((col for col in range(table.columnCount()) if table.horizontalHeaderItem(col)
                          and table.horizontalHeaderItem(col).text().lower().replace(" ", "_") in candidates), None)
        if preferred is not None:
            spare = table.viewport().width() - header.length()
            if spare > 0:
                table.setColumnWidth(preferred, table.columnWidth(preferred) + spare)
