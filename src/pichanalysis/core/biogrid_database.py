"""BioGRID TAB 3.0 offline evidence snapshots and indexed queries."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
import shutil
import sqlite3
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from .database_registry import DatabaseState

DOWNLOAD_ROOT = "https://downloads.thebiogrid.org/Download/BioGRID"
LICENSE = "MIT License"
FORMAT = "BioGRID TAB 3.0"

FIELDS = (
    "#BioGRID Interaction ID", "Entrez Gene Interactor A", "Entrez Gene Interactor B",
    "BioGRID ID Interactor A", "BioGRID ID Interactor B", "Systematic Name Interactor A",
    "Systematic Name Interactor B", "Official Symbol Interactor A", "Official Symbol Interactor B",
    "Synonyms Interactor A", "Synonyms Interactor B", "Experimental System", "Experimental System Type",
    "Author", "Publication Source", "Organism ID Interactor A", "Organism ID Interactor B",
    "Throughput", "Quantitative Score", "Post Translational Modification", "Qualifications", "Tags",
    "Source Database", "SWISS-PROT Accessions Interactor A", "TREMBL Accessions Interactor A",
    "REFSEQ Accessions Interactor A", "SWISS-PROT Accessions Interactor B",
    "TREMBL Accessions Interactor B", "REFSEQ Accessions Interactor B", "Ontology Term IDs",
    "Ontology Term Names", "Ontology Term Categories", "Ontology Term Qualifier IDs",
    "Ontology Term Qualifier Names", "Ontology Term Types", "Organism Name Interactor A",
    "Organism Name Interactor B",
)


class BioGridCancelled(RuntimeError): pass


def _now(): return datetime.now(timezone.utc).isoformat()


def _sha(path):
    digest=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):digest.update(block)
    return digest.hexdigest()


def _value(row, name):
    value=str(row.get(name,"-")).strip()
    return "" if value == "-" else value


def _streams(path: Path):
    data=Path(path).read_bytes()
    if zipfile.is_zipfile(io.BytesIO(data)):
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            names=[name for name in archive.namelist() if name.lower().endswith((".tab3.txt",".txt")) and not name.endswith("/")]
            if not names:raise ValueError("BioGRID archive contains no TAB 3.0 text files.")
            for name in names:yield name,io.StringIO(archive.read(name).decode("utf-8-sig"))
    else:yield Path(path).name,io.StringIO(data.decode("utf-8-sig"))


def parse_tab3(path: Path, taxonomy_ids=()):
    selected={str(item) for item in taxonomy_ids if str(item)};records=[]
    for source_name,stream in _streams(path):
        reader=csv.DictReader(stream,delimiter="\t")
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError("BioGRID file does not match the official 37-column TAB 3.0 header.")
        for line,row in enumerate(reader,2):
            tax_a=_value(row,"Organism ID Interactor A");tax_b=_value(row,"Organism ID Interactor B")
            if selected and not ({tax_a,tax_b}&selected):continue
            interaction_type=_value(row,"Experimental System Type").lower()
            if interaction_type not in {"physical","genetic"}:raise ValueError(f"Invalid BioGRID interaction type at {source_name}:{line}.")
            a=_value(row,"BioGRID ID Interactor A");b=_value(row,"BioGRID ID Interactor B")
            records.append({"interaction_id":_value(row,"#BioGRID Interaction ID"),"biogrid_a":a,"biogrid_b":b,
                "entrez_a":_value(row,"Entrez Gene Interactor A"),"entrez_b":_value(row,"Entrez Gene Interactor B"),
                "systematic_a":_value(row,"Systematic Name Interactor A"),"systematic_b":_value(row,"Systematic Name Interactor B"),
                "symbol_a":_value(row,"Official Symbol Interactor A"),"symbol_b":_value(row,"Official Symbol Interactor B"),
                "synonyms_a":_value(row,"Synonyms Interactor A"),"synonyms_b":_value(row,"Synonyms Interactor B"),
                "swissprot_a":_value(row,"SWISS-PROT Accessions Interactor A"),"swissprot_b":_value(row,"SWISS-PROT Accessions Interactor B"),
                "trembl_a":_value(row,"TREMBL Accessions Interactor A"),"trembl_b":_value(row,"TREMBL Accessions Interactor B"),
                "refseq_a":_value(row,"REFSEQ Accessions Interactor A"),"refseq_b":_value(row,"REFSEQ Accessions Interactor B"),
                "tax_id_a":tax_a,"tax_id_b":tax_b,"organism_a":_value(row,"Organism Name Interactor A"),"organism_b":_value(row,"Organism Name Interactor B"),
                "interaction_type":interaction_type,"experimental_system":_value(row,"Experimental System"),
                "throughput":_value(row,"Throughput"),"author":_value(row,"Author"),"publication":_value(row,"Publication Source"),
                "score":_value(row,"Quantitative Score"),"ptm":_value(row,"Post Translational Modification"),
                "qualifications":_value(row,"Qualifications"),"tags":_value(row,"Tags"),"source_database":_value(row,"Source Database"),
                "ontology_ids":_value(row,"Ontology Term IDs"),"ontology_names":_value(row,"Ontology Term Names"),
                "ontology_categories":_value(row,"Ontology Term Categories"),"ontology_qualifier_ids":_value(row,"Ontology Term Qualifier IDs"),
                "ontology_qualifier_names":_value(row,"Ontology Term Qualifier Names"),"ontology_types":_value(row,"Ontology Term Types"),
                "interspecies":int(tax_a!=tax_b),"pair_key":"|".join(sorted((f"{tax_a}:{a}",f"{tax_b}:{b}"))),
                "source_file":source_name,"source_line":line,"raw_json":json.dumps(row,ensure_ascii=False)})
    return records


class BioGridDatabase:
    def __init__(self,database_root):
        self.root=Path(database_root)/"biogrid";self.snapshots=self.root/"snapshots";self.active_pointer=self.root/"active.json"
    def manifest(self,snapshot=None):
        target=Path(snapshot) if snapshot else self.active_snapshot()
        try:return json.loads((target/"manifest.json").read_text(encoding="utf-8")) if target else {}
        except (OSError,ValueError):return {}
    def active_snapshot(self):
        try:
            target=self.snapshots/json.loads(self.active_pointer.read_text(encoding="utf-8"))["snapshot_id"]
            return target if self.manifest(target).get("status")==DatabaseState.READY else None
        except (OSError,ValueError,KeyError):return None
    def state(self):return DatabaseState.READY if self.active_snapshot() else DatabaseState.NOT_INSTALLED
    def install_file(self,source,*,version="Unknown",taxonomy_ids=(),source_url=None,release_date="Unknown",cancel_requested=None,progress=None):
        sid=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ");snapshot=self.snapshots/sid;(snapshot/"raw").mkdir(parents=True)
        previous=self.active_snapshot();manifest={"schema_version":1,"database":"BioGRID","snapshot_id":sid,"status":DatabaseState.DOWNLOADING,
            "version":version,"release_date":release_date,"license":LICENSE,"format":FORMAT,"source_url":source_url,
            "selected_taxonomy_ids":[str(item) for item in taxonomy_ids],"created_at":_now(),"previous_snapshot":previous.name if previous else None,
            "scientific_caveats":["Physical interaction does not necessarily mean direct molecular binding.","Genetic interactions are not physical interactions.","No record is not evidence of no interaction.","BioGRID scores remain source-native and are not combined with STRING scores."]}
        self._json(snapshot/"manifest.json",manifest)
        try:
            if cancel_requested and cancel_requested():raise BioGridCancelled("BioGRID installation was canceled.")
            raw=snapshot/"raw"/Path(source).name;shutil.copy2(source,raw);records=parse_tab3(raw,taxonomy_ids)
            if cancel_requested and cancel_requested():raise BioGridCancelled("BioGRID installation was canceled.")
            self._index(snapshot/"biogrid.sqlite",records,cancel_requested,progress)
            manifest.update(status=DatabaseState.READY,completed_at=_now(),record_count=len(records),
                physical_count=sum(r["interaction_type"]=="physical" for r in records),genetic_count=sum(r["interaction_type"]=="genetic" for r in records),
                interspecies_count=sum(r["interspecies"] for r in records),organisms=sorted({r["tax_id_a"] for r in records}|{r["tax_id_b"] for r in records}),
                original_file={"name":raw.name,"size":raw.stat().st_size,"sha256":_sha(raw)},
                processed_file={"name":"biogrid.sqlite","size":(snapshot/"biogrid.sqlite").stat().st_size,"sha256":_sha(snapshot/"biogrid.sqlite")})
            self._json(snapshot/"manifest.json",manifest);self._json(self.active_pointer,{"snapshot_id":sid,"activated_at":_now()});return snapshot
        except BioGridCancelled:
            manifest["status"]=DatabaseState.CANCELLED;self._json(snapshot/"manifest.json",manifest);raise
        except Exception as error:
            manifest["status"]=DatabaseState.ERROR;manifest["last_error"]=str(error);self._json(snapshot/"manifest.json",manifest);raise
    def download(self,*,version="LATEST",taxonomy_ids=(),cancel_requested=None,progress=None):
        if version!="LATEST" and not re.fullmatch(r"\d+\.\d+\.\d+",version):raise ValueError("BioGRID version must be LATEST or a numeric release.")
        folder="Latest-Release" if version=="LATEST" else f"Release-Archive/BIOGRID-{version}"
        name=f"BIOGRID-ORGANISM-{version}.tab3.zip";url=f"{DOWNLOAD_ROOT}/{folder}/{name}"
        staging=self.root/"downloads"/datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ");staging.mkdir(parents=True);target=staging/name
        try:
            request=urllib.request.Request(url,headers={"User-Agent":"PichAnalysis/0.2"})
            with urllib.request.urlopen(request,timeout=60) as response,target.open("wb") as output:
                total=int(response.headers.get("Content-Length") or 0);done=0;modified=response.headers.get("Last-Modified") or "Unknown"
                while True:
                    if cancel_requested and cancel_requested():raise BioGridCancelled("BioGRID download was canceled.")
                    block=response.read(1024*1024)
                    if not block:break
                    output.write(block);done+=len(block)
                    if progress:progress({"stage":"download","bytes_downloaded":done,"bytes_total":total})
            return self.install_file(target,version=version,taxonomy_ids=taxonomy_ids,source_url=url,release_date=modified,cancel_requested=cancel_requested,progress=progress)
        finally:
            if staging.is_dir():shutil.rmtree(staging)
    def verify(self,snapshot=None):
        target=Path(snapshot) if snapshot else self.active_snapshot();manifest=self.manifest(target)
        if not target or manifest.get("status")!=DatabaseState.READY:return False
        for key,folder in (("original_file","raw"),("processed_file","")):
            item=manifest.get(key,{});path=target/folder/item.get("name","missing")
            if not path.is_file() or _sha(path)!=item.get("sha256"):return False
        return True
    def query(self,identifier,*,taxonomy_id=None,interaction_type=None,experimental_system=None,publication=None,snapshot=None):
        target=Path(snapshot) if snapshot else self.active_snapshot()
        if not target or not self.verify(target):return []
        clauses=["p.identifier=?"];values=[identifier]
        for column,value in (("p.tax_id",taxonomy_id),("i.interaction_type",interaction_type),("i.experimental_system",experimental_system),("i.publication",publication)):
            if value is not None:clauses.append(column+"=?");values.append(str(value))
        connection=sqlite3.connect(target/"biogrid.sqlite");connection.row_factory=sqlite3.Row
        try:return [dict(row) for row in connection.execute("SELECT DISTINCT i.* FROM participant_index p JOIN interactions i ON i.record_id=p.record_id WHERE "+" AND ".join(clauses)+" ORDER BY i.interaction_id,i.record_id",values)]
        finally:connection.close()
    def query_pair(self,biogrid_a,biogrid_b,tax_a,tax_b,snapshot=None):
        key="|".join(sorted((f"{tax_a}:{biogrid_a}",f"{tax_b}:{biogrid_b}")));target=Path(snapshot) if snapshot else self.active_snapshot()
        if not target or not self.verify(target):return []
        connection=sqlite3.connect(target/"biogrid.sqlite");connection.row_factory=sqlite3.Row
        try:return [dict(row) for row in connection.execute("SELECT * FROM interactions WHERE pair_key=? ORDER BY interaction_id,record_id",(key,))]
        finally:connection.close()
    def aggregate_pair(self,biogrid_a,biogrid_b,tax_a,tax_b,snapshot=None):
        evidence=self.query_pair(biogrid_a,biogrid_b,tax_a,tax_b,snapshot)
        ids={row["interaction_id"] for row in evidence}
        return {"pair_key":"|".join(sorted((f"{tax_a}:{biogrid_a}",f"{tax_b}:{biogrid_b}"))),
            "record_count":len(evidence),"distinct_interaction_count":len(ids),
            "duplicate_record_count":len(evidence)-len(ids),
            "interaction_types":sorted({row["interaction_type"] for row in evidence}),
            "experimental_systems":sorted({row["experimental_system"] for row in evidence}),
            "publications":sorted({row["publication"] for row in evidence}),"evidence":evidence}
    def remove_snapshot(self,sid):
        target=(self.snapshots/sid).resolve()
        if target.parent!=self.snapshots.resolve() or not target.is_dir():raise ValueError("Invalid snapshot.")
        active=self.active_snapshot()
        if active and active.resolve()==target:self.active_pointer.unlink(missing_ok=True)
        shutil.rmtree(target)
    def remove_all(self):
        if self.root.is_dir():shutil.rmtree(self.root)
    @staticmethod
    def _index(path,records,cancel,progress):
        connection=sqlite3.connect(path)
        try:
            columns=tuple(records[0]) if records else ("interaction_id","biogrid_a","biogrid_b","entrez_a","entrez_b","systematic_a","systematic_b","symbol_a","symbol_b","synonyms_a","synonyms_b","swissprot_a","swissprot_b","trembl_a","trembl_b","refseq_a","refseq_b","tax_id_a","tax_id_b","organism_a","organism_b","interaction_type","experimental_system","throughput","author","publication","score","ptm","qualifications","tags","source_database","ontology_ids","ontology_names","ontology_categories","ontology_qualifier_ids","ontology_qualifier_names","ontology_types","interspecies","pair_key","source_file","source_line","raw_json")
            connection.execute("CREATE TABLE interactions(record_id INTEGER PRIMARY KEY,"+",".join(f'\"{c}\" TEXT' for c in columns)+")")
            connection.execute("CREATE TABLE participant_index(record_id INTEGER,side TEXT,id_type TEXT,identifier TEXT,tax_id TEXT)")
            for index,row in enumerate(records,1):
                if cancel and cancel():raise BioGridCancelled("BioGRID indexing was canceled.")
                connection.execute("INSERT INTO interactions("+",".join(f'\"{c}\"' for c in columns)+") VALUES("+",".join("?" for _ in columns)+")",tuple(row[c] for c in columns))
                for side in ("a","b"):
                    tax=row[f"tax_id_{side}"]
                    identifiers=(("biogrid",row[f"biogrid_{side}"]),("entrez",row[f"entrez_{side}"]),("symbol",row[f"symbol_{side}"]),("systematic",row[f"systematic_{side}"]))
                    for kind,value in identifiers:
                        if value:connection.execute("INSERT INTO participant_index VALUES(?,?,?,?,?)",(index,side.upper(),kind,value,tax))
                    for kind in ("synonyms","swissprot","trembl","refseq"):
                        for value in filter(None,row[f"{kind}_{side}"].split("|")):connection.execute("INSERT INTO participant_index VALUES(?,?,?,?,?)",(index,side.upper(),kind,value,tax))
                if progress and index%1000==0:progress({"stage":"indexing","done":index,"total":len(records)})
            connection.execute("CREATE INDEX participant_identifier ON participant_index(identifier,tax_id)");connection.execute("CREATE INDEX interaction_pair ON interactions(pair_key)");connection.execute("CREATE INDEX interaction_type ON interactions(interaction_type,experimental_system)");connection.execute("CREATE INDEX interaction_publication ON interactions(publication)");connection.commit()
        finally:connection.close()
    @staticmethod
    def _json(path,value):
        path.parent.mkdir(parents=True,exist_ok=True);part=path.with_name(path.name+".part");part.write_text(json.dumps(value,indent=2,ensure_ascii=False),encoding="utf-8");os.replace(part,path)
