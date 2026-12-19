"""Optional offline HPA and COMPARTMENTS localization snapshots."""
from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import shutil
import sqlite3
import urllib.request
import urllib.parse
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from .database_registry import DatabaseState

HPA_URL = "https://www.proteinatlas.org/download/subcellular_location.tsv.zip"
HPA_PAGE = "https://www.proteinatlas.org/humanproteome/subcellular/data"
COMPARTMENTS_BASE = "https://download.jensenlab.org"
COMPARTMENTS_ORGANISMS = {
    "human": ("Homo sapiens", "9606"), "mouse": ("Mus musculus", "10090"),
    "rat": ("Rattus norvegicus", "10116"), "fly": ("Drosophila melanogaster", "7227"),
    "worm": ("Caenorhabditis elegans", "6239"), "yeast": ("Saccharomyces cerevisiae", "559292"),
    "arabidopsis": ("Arabidopsis thaliana", "3702"),
}
COMPARTMENTS_CHANNELS = ("integrated", "knowledge", "experiments", "textmining", "predictions")


class LocalizationCancelled(RuntimeError): pass


def _now(): return datetime.now(timezone.utc).isoformat()


def _sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""): digest.update(block)
    return digest.hexdigest()


def _split(value: str) -> list[str]:
    return [part.strip() for part in str(value or "").split(";") if part.strip()]


def parse_hpa(path: Path) -> list[dict]:
    data = Path(path).read_bytes()
    if zipfile.is_zipfile(io.BytesIO(data)):
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            names = [name for name in archive.namelist() if name.lower().endswith(".tsv")]
            if len(names) != 1: raise ValueError("HPA archive must contain exactly one TSV file.")
            text = archive.read(names[0]).decode("utf-8-sig")
    else: text = data.decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    required = {"Gene", "Gene name", "Reliability", "Enhanced", "Supported", "Approved", "Uncertain", "GO id"}
    if not reader.fieldnames or not required.issubset(reader.fieldnames):
        raise ValueError("HPA subcellular file does not contain the official headers.")
    rows = []
    for source in reader:
        gene = source["Gene"].strip()
        if not gene: continue
        for category in ("Enhanced", "Supported", "Approved", "Uncertain"):
            for location in _split(source.get(category, "")):
                rows.append({"identifier": gene, "gene_name": source["Gene name"].strip(),
                    "location": location, "go_id": source.get("GO id", "").strip(),
                    "channel": "immunofluorescence", "evidence_category": category,
                    "reliability": source["Reliability"].strip(), "score": None,
                    "propagated": 0, "raw_json": json.dumps(source, ensure_ascii=False)})
    return rows


def parse_compartments(path: Path, channel: str) -> list[dict]:
    if channel not in COMPARTMENTS_CHANNELS: raise ValueError("Unsupported COMPARTMENTS channel.")
    rows = []
    with Path(path).open("r", encoding="utf-8-sig", newline="") as stream:
        for number, fields in enumerate(csv.reader(stream, delimiter="\t"), 1):
            if not fields: continue
            if len(fields) != 5: raise ValueError(f"Invalid COMPARTMENTS row {number}: expected five columns.")
            try: score = float(fields[4])
            except ValueError as error: raise ValueError(f"Invalid COMPARTMENTS score at row {number}.") from error
            rows.append({"identifier": fields[0], "gene_name": fields[1], "go_id": fields[2],
                "location": fields[3], "score": score, "channel": channel,
                "evidence_category": channel, "reliability": "", "propagated": 1,
                "raw_json": json.dumps(fields, ensure_ascii=False)})
    return rows


class LocalizationDatabase:
    def __init__(self, database_root: Path, database_id: str):
        if database_id not in {"hpa", "compartments"}: raise ValueError("Unknown localization database.")
        self.database_id = database_id
        self.root = Path(database_root) / database_id
        self.snapshots = self.root / "snapshots"
        self.active_pointer = self.root / "active.json"

    def manifest(self, snapshot=None):
        target = Path(snapshot) if snapshot else self.active_snapshot()
        try: return json.loads((target / "manifest.json").read_text(encoding="utf-8")) if target else {}
        except (OSError, ValueError): return {}

    def active_snapshot(self):
        try:
            target = self.snapshots / json.loads(self.active_pointer.read_text(encoding="utf-8"))["snapshot_id"]
            return target if self.manifest(target).get("status") == DatabaseState.READY else None
        except (OSError, ValueError, KeyError): return None

    def state(self):
        if self.active_snapshot(): return DatabaseState.READY
        return DatabaseState.NOT_INSTALLED

    def install_files(self, files: dict[str, Path], *, organism="human", version="Unknown",
                      source_urls: dict[str, str] | None = None, cancel_requested=None, progress=None):
        if self.database_id == "hpa" and organism != "human": raise ValueError("HPA subcellular data are human-only.")
        if organism not in COMPARTMENTS_ORGANISMS: raise ValueError("Unsupported organism.")
        snapshot_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        snapshot = self.snapshots / snapshot_id
        (snapshot / "raw").mkdir(parents=True)
        previous = self.active_snapshot()
        manifest = {"schema_version": 1, "database": self.database_id,
            "snapshot_id": snapshot_id, "status": DatabaseState.DOWNLOADING,
            "version": version, "organism": COMPARTMENTS_ORGANISMS[organism][0],
            "taxonomy_id": COMPARTMENTS_ORGANISMS[organism][1], "created_at": _now(),
            "license": "CC BY 4.0", "source_urls": source_urls or {}, "files": [],
            "previous_snapshot": previous.name if previous else None,
            "absence_semantics": "No annotation is not evidence of biological absence.",
            "score_policy": "Scores are source-native and are never combined across databases.",
            "go_propagation": self.database_id == "compartments"}
        self._write_json(snapshot / "manifest.json", manifest)
        try:
            all_rows = []
            for index, (component, supplied) in enumerate(files.items(), 1):
                if cancel_requested and cancel_requested(): raise LocalizationCancelled("Localization database installation was canceled.")
                source = Path(supplied); target = snapshot / "raw" / source.name
                shutil.copy2(source, target)
                rows = parse_hpa(target) if self.database_id == "hpa" else parse_compartments(target, component)
                all_rows.extend(rows)
                manifest["files"].append({"component": component, "name": target.name,
                    "source_url": (source_urls or {}).get(component), "size": target.stat().st_size,
                    "sha256": _sha(target)})
                if progress: progress({"stage": "processing", "done": index, "total": len(files), "component": component})
            self._write_index(snapshot / "localization.sqlite", all_rows)
            manifest["processed"] = {"name": "localization.sqlite", "size": (snapshot / "localization.sqlite").stat().st_size,
                "sha256": _sha(snapshot / "localization.sqlite")}
            manifest["record_count"] = len(all_rows); manifest["status"] = DatabaseState.READY
            manifest["completed_at"] = _now(); self._write_json(snapshot / "manifest.json", manifest)
            self._write_json(self.active_pointer, {"snapshot_id": snapshot_id, "activated_at": _now()})
            return snapshot
        except LocalizationCancelled:
            manifest["status"] = DatabaseState.CANCELLED; self._write_json(snapshot / "manifest.json", manifest); raise
        except Exception as error:
            manifest["status"] = DatabaseState.ERROR; manifest["last_error"] = str(error)
            self._write_json(snapshot / "manifest.json", manifest); raise

    def download(self, *, organism="human", channels=(), cancel_requested=None, progress=None):
        selected = ("subcellular_location",) if self.database_id == "hpa" else tuple(dict.fromkeys(channels))
        if not selected: raise ValueError("Select at least one COMPARTMENTS channel.")
        urls = ({"subcellular_location": HPA_URL} if self.database_id == "hpa" else
                {channel: compartments_url(organism, channel) for channel in selected})
        staging = self.root / "downloads" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        staging.mkdir(parents=True)
        files = {}
        try:
            for index, (component, url) in enumerate(urls.items(), 1):
                target = staging / Path(urllib.parse.urlparse(url).path).name
                request = urllib.request.Request(url, headers={"User-Agent": "PichAnalysis/0.2"})
                with urllib.request.urlopen(request, timeout=60) as response, target.open("wb") as output:
                    total = int(response.headers.get("Content-Length") or 0); done = 0
                    while True:
                        if cancel_requested and cancel_requested(): raise LocalizationCancelled("Localization database download was canceled.")
                        block = response.read(1024 * 1024)
                        if not block: break
                        output.write(block); done += len(block)
                        if progress: progress({"stage":"download", "file_index":index, "file_total":len(urls),
                            "component":component, "bytes_downloaded":done, "bytes_total":total})
                files[component] = target
            return self.install_files(files, organism=organism,
                version="26.0 (Ensembl 109)" if self.database_id == "hpa" else "Unknown (weekly rolling release)",
                source_urls=urls, cancel_requested=cancel_requested, progress=progress)
        finally:
            if staging.is_dir(): shutil.rmtree(staging)

    def verify(self, snapshot=None):
        target = Path(snapshot) if snapshot else self.active_snapshot()
        manifest = self.manifest(target)
        if not target or manifest.get("status") != DatabaseState.READY: return False
        for item in manifest.get("files", []):
            path = target / "raw" / item["name"]
            if not path.is_file() or _sha(path) != item["sha256"]: return False
        processed = manifest.get("processed", {}); path = target / processed.get("name", "missing")
        return path.is_file() and _sha(path) == processed.get("sha256")

    def query(self, identifier: str, snapshot=None):
        target = Path(snapshot) if snapshot else self.active_snapshot()
        if not target or not self.verify(target): return []
        connection = sqlite3.connect(target / "localization.sqlite")
        try:
            connection.row_factory = sqlite3.Row
            return [dict(row) for row in connection.execute(
                "SELECT * FROM localization WHERE identifier=? ORDER BY channel, location, score DESC", (identifier,))]
        finally:
            connection.close()

    def remove_snapshot(self, snapshot_id: str):
        target = (self.snapshots / snapshot_id).resolve()
        if target.parent != self.snapshots.resolve() or not target.is_dir(): raise ValueError("Invalid snapshot.")
        active = self.active_snapshot()
        if active and active.resolve() == target: self.active_pointer.unlink(missing_ok=True)
        shutil.rmtree(target)

    def remove_all(self):
        if self.root.is_dir(): shutil.rmtree(self.root)

    @staticmethod
    def _write_index(path, rows):
        connection = sqlite3.connect(path)
        try:
            connection.execute("CREATE TABLE localization(identifier TEXT, gene_name TEXT, go_id TEXT, location TEXT, channel TEXT, evidence_category TEXT, reliability TEXT, score REAL, propagated INTEGER, raw_json TEXT)")
            connection.execute("CREATE INDEX localization_identifier ON localization(identifier)")
            connection.execute("CREATE INDEX localization_go ON localization(go_id)")
            connection.executemany("INSERT INTO localization VALUES (:identifier,:gene_name,:go_id,:location,:channel,:evidence_category,:reliability,:score,:propagated,:raw_json)", rows)
            connection.commit()
        finally:
            connection.close()

    @staticmethod
    def _write_json(path, value):
        path.parent.mkdir(parents=True, exist_ok=True); part = path.with_name(path.name + ".part")
        part.write_text(json.dumps(value, indent=2, ensure_ascii=False), encoding="utf-8"); os.replace(part, path)


def compartments_url(organism: str, channel: str) -> str:
    if organism not in COMPARTMENTS_ORGANISMS or channel not in COMPARTMENTS_CHANNELS: raise ValueError("Unsupported selection.")
    if channel == "experiments" and organism != "human": raise ValueError("The official experiments channel is available for human only.")
    return f"{COMPARTMENTS_BASE}/{organism}_compartment_{channel}_full.tsv"
