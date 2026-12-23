import json

import pytest
from PySide6.QtWidgets import QApplication

from pichanalysis.core.database_manager import DatabaseManager
from pichanalysis.core.pathway_explorer import ReactomePathwayRepository
from pichanalysis.ui.pathway_explorer_page import PathwayCard
from pichanalysis.core.reactome_interactive import ReactomeInteractiveError, parse_reactome_pair
from pichanalysis.core.databases.reactome import ReactomeDownloadCancelled
from pichanalysis.ui.database_manager_page import ReactomeInteractiveDownloadWorker
from test_pathway_explorer_reactome import source


def pair(root, stable_id="R-HSA-2"):
    root.mkdir(parents=True, exist_ok=True)
    layout = {
        "stableId": stable_id, "dbId": 2, "displayName": "Child pathway",
        "minX": 0, "minY": 0, "maxX": 200, "maxY": 100,
        "nodes": [
            {"id": 11, "reactomeId": 101, "displayName": "TP53", "schemaClass": "Protein", "minX": 10, "minY": 10, "maxX": 70, "maxY": 30,
             "connectors": [{"edgeId": 21, "type": "INPUT"}], "attachments": [{"label": "P"}]},
            {"id": 12, "reactomeId": 102, "displayName": "ATP", "schemaClass": "Chemical", "minX": 100, "minY": 10, "maxX": 130, "maxY": 40},
        ],
        "edges": [{"id": 21, "reactomeId": 201, "displayName": "reaction", "schemaClass": "Reaction", "minX": 70, "minY": 20, "maxX": 100, "maxY": 20,
                   "segments": [{"from": {"x": 70, "y": 20}, "to": {"x": 100, "y": 20}}]}],
        "compartments": [{"id": 31, "reactomeId": 301, "displayName": "cytosol", "minX": 0, "minY": 0, "maxX": 200, "maxY": 100, "componentIds": [11, 12]}],
        "notes": [], "links": [], "shadows": [{"id": 41, "displayName": "shadow", "minX": 1, "minY": 1, "maxX": 2, "maxY": 2}],
    }
    graph = {
        "stId": stable_id, "dbId": 2, "speciesName": "Homo sapiens",
        "nodes": [
            {"dbId": 101, "stId": "R-HSA-101", "schemaClass": "EntityWithAccessionedSequence", "displayName": "TP53", "identifier": "P04637", "geneNames": ["TP53"], "parents": [201], "children": [], "speciesId": 48887},
            {"dbId": 102, "stId": "R-ALL-102", "schemaClass": "SimpleEntity", "displayName": "ATP", "identifier": "CHEBI:15422", "diagramIds": [12]},
        ],
        "edges": [{"dbId": 201, "stId": "R-HSA-201", "schemaClass": "ReactionlikeEvent", "displayName": "reaction", "inputs": [101], "outputs": [102], "catalysts": [101], "activators": [], "inhibitors": [], "requirements": [], "preceding": [], "following": [], "diagramIds": [21]}],
        "subpathways": [],
    }
    (root / f"{stable_id}.json").write_text(json.dumps(layout), encoding="utf-8")
    (root / f"{stable_id}.graph.json").write_text(json.dumps(graph), encoding="utf-8")
    return root


def ready_manager(tmp_path):
    manager = DatabaseManager(tmp_path / "db")
    snap = manager.reactome.install_from_directory(source(tmp_path / "source"))
    manifest = manager.reactome.manifest(snap)
    manifest["release_version"] = "99"
    manager.reactome._write_manifest(snap, manifest)
    return manager


def test_official_pair_preserves_native_fields_and_rejects_mismatch(tmp_path):
    root = pair(tmp_path / "pair")
    model = parse_reactome_pair((root / "R-HSA-2.json").read_bytes(), (root / "R-HSA-2.graph.json").read_bytes(), "R-HSA-2")
    assert model.nodes[0].raw["attachments"] == [{"label": "P"}]
    assert model.edges[0].raw["segments"][0]["to"] == {"x": 100, "y": 20}
    assert model.graph_events[0].catalysts == ("101",)
    with pytest.raises(ReactomeInteractiveError, match="Stable ID mismatch"):
        parse_reactome_pair((root / "R-HSA-2.json").read_bytes(), (root / "R-HSA-2.graph.json").read_bytes(), "R-HSA-9")


def test_versioned_snapshot_integrity_offline_loading_and_failed_update(tmp_path):
    manager = ready_manager(tmp_path)
    old = manager.reactome.active_snapshot()
    installed = manager.reactome.install_interactive_from_directory(pair(tmp_path / "pair"))
    assert installed != old and manager.reactome.verify_interactive()
    manifest = manager.reactome.interactive_manifest()
    assert manifest["release_version"] == "99" and manifest["tax_id"] == "9606"
    assert all(item["sha256"] and not item["relative_path"].startswith("/") for item in manifest["files"])
    model = ReactomePathwayRepository(manager).load("R-HSA-2")
    assert model.graphics and model.reactions[0].attributes["catalysts"] == ("101",)
    protein = next(item for item in model.entities if item.entity_id.startswith("reactome:") and item.attributes.get("uniprot_accession"))
    assert protein.attributes["uniprot_accession"] == "P04637"
    assert protein.entity_id in next(item for item in model.graphics if item.entry_id == "101").entity_ids
    QApplication.instance() or QApplication([])
    card = PathwayCard(model)
    assert card.view.scene().items() and card.reactions.rowCount() == 1
    bad = pair(tmp_path / "bad")
    (bad / "R-HSA-2.graph.json").unlink()
    with pytest.raises(ValueError, match="Missing Reactome graph JSON"):
        manager.reactome.install_interactive_from_directory(bad)
    assert manager.reactome.active_snapshot() == installed
    (installed / manifest["files"][0]["relative_path"]).write_text("tampered", encoding="utf-8")
    assert not manager.reactome.verify_interactive()


def test_worker_cancellation_preserves_active_snapshot_and_remove_is_snapshot_safe(tmp_path):
    manager = ready_manager(tmp_path)
    active = manager.reactome.active_snapshot()
    class CancelProvider:
        def download_url(self, _url, _destination, _name, progress=None, cancel_requested=None):
            raise ReactomeDownloadCancelled("Reactome interactive resource download was canceled.")
    worker = ReactomeInteractiveDownloadWorker(manager, CancelProvider())
    canceled=[];worker.canceled.connect(canceled.append);worker.run()
    assert canceled and manager.reactome.active_snapshot() == active
    installed = manager.reactome.install_interactive_from_directory(pair(tmp_path / "pair"))
    replacement = manager.reactome.remove_interactive()
    assert replacement != installed and not manager.reactome.is_interactive_ready()
    assert installed.is_dir() and manager.reactome.active_snapshot() == replacement
