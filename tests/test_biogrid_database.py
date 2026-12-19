from __future__ import annotations

import csv
import json
import zipfile

import pytest
from PySide6.QtWidgets import QApplication

from pichanalysis.core.biogrid_database import BioGridCancelled,BioGridDatabase,FIELDS,parse_tab3
from pichanalysis.core.database_manager import DatabaseManager
from pichanalysis.ui.biogrid_database_card import BioGridDatabaseCard


def _row(interaction_id,a,b,*,kind="physical",system="Affinity Capture-MS",tax_a="9606",tax_b="9606",publication="PUBMED:123",score="-",symbol_a="GENEA",symbol_b="GENEB"):
    row={name:"-" for name in FIELDS};row.update({"#BioGRID Interaction ID":interaction_id,"Entrez Gene Interactor A":a,"Entrez Gene Interactor B":b,"BioGRID ID Interactor A":"BG"+a,"BioGRID ID Interactor B":"BG"+b,"Systematic Name Interactor A":"SYS"+a,"Systematic Name Interactor B":"SYS"+b,"Official Symbol Interactor A":symbol_a,"Official Symbol Interactor B":symbol_b,"Synonyms Interactor A":"A1|AMBIG","Synonyms Interactor B":"B1|AMBIG","Experimental System":system,"Experimental System Type":kind,"Author":"Curator A (2026)","Publication Source":publication,"Organism ID Interactor A":tax_a,"Organism ID Interactor B":tax_b,"Throughput":"Low Throughput","Quantitative Score":score,"Post Translational Modification":"phosphorylation","Qualifications":"direct interaction","Tags":"test","Source Database":"BioGRID","SWISS-PROT Accessions Interactor A":"P00001","SWISS-PROT Accessions Interactor B":"P00002","REFSEQ Accessions Interactor A":"NP_1","REFSEQ Accessions Interactor B":"NP_2","Organism Name Interactor A":"Homo sapiens" if tax_a=="9606" else "Mus musculus","Organism Name Interactor B":"Homo sapiens" if tax_b=="9606" else "Mus musculus"});return row


def fixture(tmp_path):
    text=tmp_path/"BIOGRID-TEST.tab3.txt";rows=[
        _row("1","1","2",publication="PUBMED:111",score="0.75"),
        _row("2","2","1",system="Two-hybrid",publication="PUBMED:222"),
        _row("3","1","2",kind="genetic",system="Synthetic Lethality",publication="PUBMED:333"),
        _row("3","1","2",kind="genetic",system="Synthetic Lethality",publication="PUBMED:333"),
        _row("4","1","9",tax_b="10090",publication="PUBMED:444",symbol_b="GeneM"),
    ]
    with text.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=FIELDS,delimiter="\t",lineterminator="\n");writer.writeheader();writer.writerows(rows)
    archive=tmp_path/"BIOGRID-ORGANISM-TEST.tab3.zip"
    with zipfile.ZipFile(archive,"w") as output:output.write(text,text.name)
    return archive


def test_tab3_parsing_preserves_evidence_identifiers_types_and_duplicates(tmp_path):
    records=parse_tab3(fixture(tmp_path))
    assert len(records)==5
    assert [row["interaction_type"] for row in records].count("physical")==3
    assert [row["interaction_type"] for row in records].count("genetic")==2
    assert sum(row["interaction_id"]=="3" for row in records)==2
    first=records[0]
    assert first["entrez_a"]=="1" and first["biogrid_b"]=="BG2"
    assert first["swissprot_a"]=="P00001" and first["publication"]=="PUBMED:111"
    assert first["score"]=="0.75" and first["ptm"]=="phosphorylation"
    assert records[-1]["interspecies"]==1 and records[-1]["tax_id_b"]=="10090"


def test_offline_queries_both_participants_pair_filters_and_ambiguity(tmp_path):
    database=BioGridDatabase(tmp_path/"databases");snapshot=database.install_file(fixture(tmp_path),version="5.0.test",source_url="official-test")
    assert database.verify(snapshot)
    assert len(database.query("1"))==5
    assert len(database.query("2"))==4
    assert len(database.query("GENEA",taxonomy_id="9606"))==5
    assert len(database.query("AMBIG",taxonomy_id="9606"))==5  # ambiguous alias matches both sides without duplicating records
    assert len(database.query("1",interaction_type="genetic"))==2
    assert len(database.query("1",experimental_system="Two-hybrid"))==1
    assert len(database.query("1",publication="PUBMED:444"))==1
    pair=database.query_pair("BG1","BG2","9606","9606")
    assert len(pair)==4 and {row["interaction_id"] for row in pair}=={"1","2","3"}
    aggregate=database.aggregate_pair("BG1","BG2","9606","9606")
    assert aggregate["record_count"]==4 and aggregate["distinct_interaction_count"]==3
    assert aggregate["duplicate_record_count"]==1 and len(aggregate["evidence"])==4
    manifest=database.manifest(snapshot)
    assert manifest["record_count"]==5 and manifest["interspecies_count"]==1
    assert manifest["original_file"]["sha256"] and manifest["processed_file"]["sha256"]


def test_taxonomy_filter_missing_fields_and_invalid_header(tmp_path):
    records=parse_tab3(fixture(tmp_path),("10090",))
    assert len(records)==1 and records[0]["interaction_id"]=="4"
    assert parse_tab3(fixture(tmp_path),("7227",))==[]
    broken=tmp_path/"broken.txt";broken.write_text("wrong\theader\n",encoding="utf-8")
    with pytest.raises(ValueError,match="37-column"):parse_tab3(broken)


def test_cancel_failed_update_integrity_and_safe_removal(tmp_path):
    database=BioGridDatabase(tmp_path/"databases");first=database.install_file(fixture(tmp_path),version="5.0.1")
    with pytest.raises(BioGridCancelled):database.install_file(fixture(tmp_path),version="5.0.2",cancel_requested=lambda:True)
    assert database.active_snapshot()==first
    bad=tmp_path/"bad.tab3.txt";bad.write_text("bad\n",encoding="utf-8")
    with pytest.raises(ValueError):database.install_file(bad,version="5.0.3")
    assert database.active_snapshot()==first
    (first/"biogrid.sqlite").write_bytes(b"tampered");assert not database.verify(first)
    result=tmp_path/"project/results/result.csv";result.parent.mkdir(parents=True);result.write_text("science\n",encoding="utf-8")
    database.remove_snapshot(first.name);assert result.read_text()=="science\n" and database.active_snapshot() is None


def test_database_manager_and_card_integration(tmp_path):
    app=QApplication.instance() or QApplication([]);manager=DatabaseManager(tmp_path/"databases")
    card=BioGridDatabaseCard(manager)
    assert card.database is manager.biogrid
    assert set(card.buttons)=={"Download","Update","Cancel","Verify","Remove","Remove all","Reinstall","Details"}
    assert card.state.text()=="Status: Not installed"
    card.close();app.processEvents()
