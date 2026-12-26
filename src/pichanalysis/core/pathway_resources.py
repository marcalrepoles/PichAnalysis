"""Explicit acquisition of supplementary resources for a single frozen pathway."""
import hashlib
import json
import re
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from .databases.kegg import VALIDATORS
from .reactome_interactive import INTERACTIVE_LICENSE, INTERACTIVE_URL, parse_reactome_pair

MAX_RESOURCE = 32 * 1024 * 1024


def _read_reactome(url):
    request = urllib.request.Request(url, headers={"User-Agent": "PichAnalysis"})
    with urllib.request.urlopen(request, timeout=30) as stream:
        if stream.geturl() != url:
            raise ValueError("The official server redirected away from the pinned release URL.")
        return stream.read(MAX_RESOURCE + 1)


def _release_marker(data):
    return next((line.strip() for line in data.decode("utf-8").splitlines()
                 if re.search(r"\bRelease\s+\d", line)), "")


def kegg_release(snapshot):
    try:
        return _release_marker((snapshot/"metadata/kegg_info.txt").read_bytes())
    except (OSError,UnicodeError):
        return ""


def _verify_kgml(data, pathway_id):
    VALIDATORS["kgml"](data)
    node = ET.fromstring(data)
    if node.get("name") != f"path:{pathway_id}":
        raise ValueError("The downloaded KGML does not identify the requested pathway.")


def supplemental_paths(snapshot, pathway_id, version=None):
    """Return only files whose separate acquisition manifest still verifies."""
    if not re.fullmatch(r"(?:[a-z][a-z0-9]{1,5}\d{5}|R-HSA-\d+)", pathway_id):
        return {}
    root = snapshot / "supplemental_pathways" / pathway_id
    try:
        meta = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
        if meta["snapshot"] != snapshot.name or meta["pathway_id"] != pathway_id:
            return {}
        if version is not None and meta["release"] != version:
            return {}
        result = {}
        for name, entry in meta["files"].items():
            if name not in {"image.png", "pathway.xml", "layout.json", "graph.json"}:
                return {}
            path = root / name
            if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != entry["sha256"]:
                return {}
            result[name] = path
        return result
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return {}


def acquire_pathway_resources(repository, reference, *, fetch_reactome=_read_reactome):
    snapshot, pathway_id = repository.snapshot, reference.pathway_id
    if not snapshot or snapshot.name != reference.snapshot_id:
        raise ValueError("The requested snapshot is unavailable.")
    if not repository.catalog().pathway_id.eq(pathway_id).any():
        raise ValueError("The pathway is absent from the requested snapshot.")
    if supplemental_paths(snapshot, pathway_id):
        return
    data, urls, unavailable = {}, {}, []
    if reference.source.casefold() == "kegg":
        if not re.fullmatch(r"[a-z][a-z0-9]{1,5}\d{5}", pathway_id):
            raise ValueError("Invalid KEGG pathway ID.")
        resources = (("images", "image.png", "images", ".png"), ("kgml", "pathway.xml", "kgml", ".xml"))
        missing = [item for item in resources if not (snapshot / item[2] / (pathway_id + item[3])).is_file()]
        if not missing:
            return
        expected = kegg_release(snapshot)
        if not expected:
            raise ValueError("The KEGG snapshot has no recorded release. Missing historical resources cannot be verified.")
        provider = repository.manager.provider
        if _release_marker(provider.fetch("info/kegg")) != expected:
            raise ValueError("KEGG REST serves a different release. Resources cannot be attached to this snapshot.")
        for component, filename, _, _ in missing:
            route = provider.pathway_routes(pathway_id)[component]
            try:
                data[filename] = provider.fetch(route)
            except urllib.error.HTTPError as error:
                if error.code != 404:
                    raise
                unavailable.append({"file":filename,"url":f"{provider.base_url}/{route}","status":404})
                continue
            urls[filename] = f"{provider.base_url}/{route}"
            if component == "kgml":
                _verify_kgml(data[filename], pathway_id)
            else:
                VALIDATORS[component](data[filename])
        if data and _release_marker(provider.fetch("info/kegg")) != expected:
            raise ValueError("The KEGG release changed during acquisition.")
        release, license_text = expected, "KEGG REST academic use; KEGG terms apply."
    elif reference.source.casefold() == "reactome":
        release = str(repository.manifest.get("release_version") or "")
        if not re.fullmatch(r"\d+", release) or not re.fullmatch(r"R-HSA-\d+", pathway_id):
            raise ValueError("A verified numeric Reactome release and human pathway ID are required.")
        if repository.database.interactive_paths(pathway_id, snapshot):
            return
        for filename, suffix in (("layout.json", ".json"), ("graph.json", ".graph.json")):
            url = INTERACTIVE_URL.format(release=release, filename=pathway_id + suffix)
            data[filename], urls[filename] = fetch_reactome(url), url
            if len(data[filename]) > MAX_RESOURCE:
                raise ValueError("The Reactome pathway resource exceeds the size limit.")
        model = parse_reactome_pair(data["layout.json"], data["graph.json"], pathway_id)
        if not model.nodes and not model.edges:
            raise ValueError("The Reactome pair has no diagram nodes or edges.")
        license_text = INTERACTIVE_LICENSE
    else:
        raise ValueError("Unsupported pathway source.")
    if not data:
        if unavailable:
            raise ValueError("The official source did not provide the missing resource for this pathway.")
        return
    if any(len(content) > MAX_RESOURCE for content in data.values()):
        raise ValueError("The pathway resource exceeds the size limit.")
    base = snapshot / "supplemental_pathways"
    base.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=base, prefix=".download-") as tmp:
        staging = Path(tmp) / "verified"
        staging.mkdir()
        files = {}
        for name, content in data.items():
            (staging / name).write_bytes(content)
            files[name] = {"url": urls[name], "sha256": hashlib.sha256(content).hexdigest()}
        (staging / "manifest.json").write_text(json.dumps({
            "snapshot": snapshot.name, "pathway_id": pathway_id, "release": release,
            "obtained_at": datetime.now(timezone.utc).isoformat(), "license": license_text, "files": files,
            "unavailable": unavailable,
        }, indent=2), encoding="utf-8")
        staging.rename(base / pathway_id)
