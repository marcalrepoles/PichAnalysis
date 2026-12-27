"""Shared, selection-driven Explore action for persisted analysis pages."""
from __future__ import annotations

from PySide6.QtWidgets import QLabel, QPushButton, QTableWidget
from .compact_controls import ActionBar
from .analysis_layout import bind_result_actions
from PySide6.QtWidgets import QTabWidget, QVBoxLayout, QWidget


def _add_result_action(page, button, hint):
    if not hasattr(page, "_result_action_bar"):
        layout = page.layout()
        panel = QWidget()
        panel_layout = QVBoxLayout(panel)
        panel_layout.setContentsMargins(0, 0, 0, 0)
        page._result_action_bar = ActionBar()
        panel_layout.addLayout(page._result_action_bar)
        layout.addWidget(panel)
        page._result_action_panel = panel
        for name in ("sections", "stage_tabs", "tabs"):
            tabs = getattr(page, name, None)
            if isinstance(tabs, QTabWidget):
                page._refresh_result_actions = bind_result_actions(tabs, panel)
                break
    page._result_action_bar.addWidget(button)
    hint.hide()
    page._result_action_panel.layout().addWidget(hint)


def _action_feedback(hint, text=""):
    hint.setText(text)
    hint.setVisible(bool(text))


IDENTIFIER_COLUMNS = (
    "feature_id", "Feature ID", "Feature Id", "source_row", "Source row", "entity_key", "reactome_entity_key", "canonical_uniprot",
    "uniprot_accession", "ncbi_gene_id", "kegg_gene_id", "string_protein_id",
    "complex_id", "GO_ID", "go_id", "Reactome_ID", "pathway_id",
    "original_id", "original_identifier", "input_id", "gene_symbol",
    "UniProt", "Gene ID",
)


def selected_identifier(page):
    """Return a selected persisted identifier; never infer one from current input."""
    candidates = [table for table in page.findChildren(QTableWidget)
                  if table.isVisible() and table.currentRow() >= 0
                  and table.selectedItems()]
    if len(candidates) != 1:
        return None
    table = candidates[0]
    headers = {table.horizontalHeaderItem(column).text(): column
               for column in range(table.columnCount())
               if table.horizontalHeaderItem(column) is not None}
    for name in IDENTIFIER_COLUMNS:
        column = headers.get(name)
        if column is not None:
            cell = table.item(table.currentRow(), column)
            if cell and cell.text().strip():
                return cell.text().strip()
    return None


def selected_record(page):
    provider=getattr(page,"protein_explorer_record",None)
    if callable(provider):
        record=provider()
        if record:return record
    preferred=[]
    for name in ("member_table","proteins","sub_genes","path_genes","interpro_proteins",
                 "pfam_proteins","protein_memberships"):
        table=getattr(page,name,None)
        if isinstance(table,QTableWidget) and table.isVisible() and table.currentRow()>=0 and table.selectedItems():
            preferred.append(table)
    tables = [table for table in page.findChildren(QTableWidget)
              if table.isVisible() and table.currentRow() >= 0 and table.selectedItems()]
    if len(preferred)==1:tables=preferred
    if len(tables) != 1: return None
    table=tables[0];row=table.currentRow();record={}
    for column in range(table.columnCount()):
        header=table.horizontalHeaderItem(column);item=table.item(row,column)
        if header and item:record[header.text()]=item.text()
    return record or None


def attach_protein_explorer_action(page, module_id, callback):
    button=QPushButton("Open in Protein Explorer");hint=QLabel("");hint.setWordWrap(True)
    _add_result_action(page, button, hint)
    def open_selected():
        record=selected_record(page)
        outputs=(getattr(page,"statistics",None) if module_id=="differential" else
                 getattr(page,"current",None) if module_id=="gsea" else
                 getattr(page,"loaded",None) if module_id=="functional_comparison" else
                 getattr(page,"loaded",None) if module_id=="experiment_comparison" else getattr(page,"outputs",None))
        if module_id=="functional_comparison" and isinstance(outputs,dict):
            config=outputs.get("config",{});metadata={**outputs.get("manifest",{}),"run_id":outputs.get("root").name,
                "comparison_config":config,"source_projects":[config.get("source_projects",{}).get(side,{}).get("source_root","") for side in ("A","B")],
                "functional_module":getattr(page,"module","")}
        elif module_id=="experiment_comparison" and isinstance(outputs,dict):
            metadata={**outputs.get("manifest",{}),"run_id":outputs.get("run_root").name,
                      "comparison_config":outputs.get("config",{}),
                      "source_projects":[outputs.get("config",{}).get(side,{}).get("source_project","") for side in ("a","b")]}
        else: metadata=outputs.get("metadata",{}) if isinstance(outputs,dict) else getattr(outputs,"metadata",{}) if outputs is not None else {}
        run_id=str(metadata.get("run_id",getattr(getattr(page,"history",None),"currentText",lambda:"" )()))
        if not record or not run_id:
            _action_feedback(hint, "Select one identifiable row from a loaded historical run first.");return
        _action_feedback(hint);callback(module_id,run_id,record,metadata)
    button.clicked.connect(open_selected);page.protein_explorer_button=button;page.protein_explorer_hint=hint
    return button


def attach_explore_action(page, module_id, callback):
    """Attach the same action to a page, using only its loaded run and selection."""
    button = QPushButton("Explore across analyses...")
    hint = QLabel("")
    hint.setWordWrap(True)
    _add_result_action(page, button, hint)

    def explore():
        outputs = getattr(page, "statistics", None) if module_id == "differential" else getattr(page, "outputs", None)
        metadata = outputs.get("metadata", {}) if isinstance(outputs, dict) else getattr(outputs, "metadata", {})
        run_id = str(metadata.get("run_id", ""))
        identifier = selected_identifier(page)
        if not run_id or not identifier:
            _action_feedback(hint, "Select one result row in the loaded run before exploring across analyses.")
            return
        _action_feedback(hint)
        callback(module_id, run_id, identifier)

    button.clicked.connect(explore)
    page.cross_module_explore_button = button
    page.cross_module_explore_hint = hint
    return button, hint

def attach_biological_context_action(page, module_id, callback):
    """One shared action over the selected row of a loaded, persisted run."""
    button = QPushButton("Biological context...")
    button.setEnabled(False)
    hint = QLabel("")
    hint.setWordWrap(True)
    _add_result_action(page, button, hint)

    def selection():
        identifier = selected_identifier(page)
        rows = [table for table in page.findChildren(QTableWidget)
                if table.isVisible() and table.currentRow() >= 0 and table.selectedItems()]
        if len(rows) == 1:
            table = rows[0]
            headers = {table.horizontalHeaderItem(column).text(): column
                for column in range(table.columnCount()) if table.horizontalHeaderItem(column)}
            for name in ("feature_id", "uniprot_accession", "canonical_uniprot",
                         "reactome_entity_key", "string_protein_id", "kegg_gene_id",
                         "gene_symbol", "original_id", "original_identifier"):
                if name in headers and table.item(table.currentRow(), headers[name]):
                    value = table.item(table.currentRow(), headers[name]).text().strip()
                    if value:
                        identifier = value
                        break
        if not identifier and module_id in {"kegg", "reactome"}:
            protein = getattr(page, "protein", None)
            identifier = str(protein.currentData() or "") if protein else ""
        outputs = getattr(page, "outputs", None)
        metadata = outputs.get("metadata", {}) if isinstance(outputs, dict) else getattr(outputs, "metadata", {})
        return str(metadata.get("run_id", "")), identifier

    def update():
        run_id, identifier = selection()
        button.setEnabled(bool(run_id and identifier))

    def explore():
        run_id, identifier = selection()
        if not run_id or not identifier:
            _action_feedback(hint, "Select one entity in a loaded run first.")
            return
        rows = [table for table in page.findChildren(QTableWidget)
                if table.isVisible() and table.currentRow() >= 0 and table.selectedItems()]
        source_row = None
        if len(rows) == 1:
            table = rows[0]
            for column in range(table.columnCount()):
                header = table.horizontalHeaderItem(column)
                if header and header.text() in {"source_row", "Source row", "Source Row"}:
                    item = table.item(table.currentRow(), column)
                    if item and item.text().isdigit():
                        source_row = int(item.text())
                    break
        _action_feedback(hint)
        callback(module_id, run_id, identifier, source_row)

    for table in page.findChildren(QTableWidget):
        table.itemSelectionChanged.connect(update)
    protein = getattr(page, "protein", None)
    if protein is not None and module_id in {"kegg", "reactome"}:
        protein.currentIndexChanged.connect(update)
    button.clicked.connect(explore)
    page.biological_context_button = button
    page.biological_context_hint = hint
    return button
