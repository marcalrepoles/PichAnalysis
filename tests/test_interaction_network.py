import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

from pichanalysis.core.interaction_network import InteractionNetworkBuilder,NetworkLimitExceeded,apply_experimental_overlay,export_network
from pichanalysis.core.pathway_overlays import OverlaySource


class StringFixture:
    def active_snapshot(self):return Path("S1")
    def manifest(self):return {"string_version":"12.0"}
    def lookup_uniprot(self,value):return {"candidate_string_ids":["9606."+value],"mapping_status":"mapped_unique"}
    def get_neighbors(self,sid,kind,score):
        return [{"protein_a":sid,"protein_b":"9606.X","combined_score":800,"coexpression":200}] if sid!="9606.X" else []
    def get_protein(self,sid):return {"preferred_name":"X"}


class BioGridFixture:
    def active_snapshot(self):return Path("B1")
    def manifest(self):return {"version":"4.4"}
    def query(self,identifier,taxonomy_id=None):
        return [{"interaction_id":"I1","biogrid_a":"BA","biogrid_b":"BB","entrez_a":"1","entrez_b":"2","symbol_a":identifier,"symbol_b":"Y","swissprot_a":identifier,"swissprot_b":"P2","tax_id_a":"9606","tax_id_b":"9606","organism_b":"Homo sapiens","interaction_type":"physical","experimental_system":"Affinity Capture-MS","publication":"PUBMED:1","score":"-"}]


def manager():return SimpleNamespace(string=StringFixture(),biogrid=BioGridFixture())


def test_network_construction_separates_evidence_identity_and_expansion_limits():
    network=InteractionNetworkBuilder(manager(),10,10).build(["P1"],sources=("string_functional","string_physical","biogrid_physical"),min_string_score=700)
    assert network.nodes["P1"].tax_id=="9606" and "seed" in network.nodes["P1"].roles
    evidence=[item for edge in network.edges.values() for item in edge.evidence]
    assert {item.interaction_type for item in evidence}=={"STRING functional association","STRING physical interaction","STRING coexpression evidence","BioGRID physical interaction"}
    assert {item.source_version for item in evidence}=={"12.0","4.4"}
    limited=InteractionNetworkBuilder(manager(),1,1)
    with pytest.raises(NetworkLimitExceeded,match="No network was truncated"):limited.build(["P1"],sources=("string_functional",))


def test_overlay_and_structural_exports_preserve_individual_evidence(tmp_path):
    network=InteractionNetworkBuilder(manager(),10,10).build(["P1"],sources=("biogrid_physical",))
    source=OverlaySource("Log2 Fold Change","R1","project","results.csv","explicit","id","log2FC",tested_column="tested")
    apply_experimental_overlay(network,pd.DataFrame({"id":["P1"],"log2FC":[2.5],"tested":[True]}),source)
    assert network.nodes["P1"].experimental["Log2 Fold Change"]["value"]==2.5
    out=export_network(network,tmp_path/"export")
    assert {"nodes.csv","interactions.csv","evidence.csv","network.graphml","provenance.json"}.issubset(x.name for x in out.iterdir())
    assert len(pd.read_csv(out/"evidence.csv"))==1
    assert "BioGRID" in json.loads((out/"provenance.json").read_text())["snapshots"]
    assert b"<graphml" in (out/"network.graphml").read_bytes()
