"""Display scientific values without rounding the stored results."""
import math

import pandas as pd
from PySide6.QtWidgets import QHeaderView, QTableWidgetItem


def scientific_item(value, column_name):
    raw = "" if pd.isna(value) else str(value)
    shown = raw
    key = str(column_name).strip().lower().replace(" ", "_")
    probability = key in {"fdr", "pvalue", "p_value", "p.adjust", "p_adjust", "adjusted_p_value"}
    fraction = "fraction" in key or key in {"generatio", "bgratio", "proteinratio"}
    if raw and (probability or fraction):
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
            if table.columnWidth(column) < width:
                table.setColumnWidth(column, width)
    if table.columnCount() == 2 and table.horizontalHeaderItem(0).text().casefold() == "metric":
        table.setColumnWidth(0, max(270, table.columnWidth(0)))
