"""Display scientific values without rounding the stored results."""
import math
import re

import pandas as pd
from PySide6.QtWidgets import QHeaderView, QTableWidgetItem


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
    header.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
    header.setStretchLastSection(True)
    for column in range(table.columnCount()):
        item = table.horizontalHeaderItem(column)
        if item:
            label = item.text()
            item.setToolTip(label)
            width = min(340, header.fontMetrics().horizontalAdvance(label) + 28)
            for row in range(min(table.rowCount(), 12)):
                cell = table.item(row, column)
                if cell:
                    width = max(width, min(320, header.fontMetrics().horizontalAdvance(cell.text()) + 22))
            if table.columnWidth(column) < width:
                table.setColumnWidth(column, width)
    if table.columnCount() == 2 and table.horizontalHeaderItem(0).text().casefold() == "metric":
        table.setColumnWidth(0, max(270, table.columnWidth(0)))
