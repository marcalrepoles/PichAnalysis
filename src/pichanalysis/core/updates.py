"""Read stable GitHub releases and verify complete installer downloads."""
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import tempfile
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener, urlopen

REPOSITORY = "marcalrepoles/PichAnalysis"
RELEASES = f"https://api.github.com/repos/{REPOSITORY}/releases?per_page=100"
MANIFEST = "pichanalysis-update.json"
TARGETS = {("windows", "x86_64"), ("macos", "x86_64"), ("macos", "arm64"), ("macos", "universal")}


def stable_version(value):
    match = re.fullmatch(r"v?(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", value)
    if not match:
        raise ValueError("Expected a stable major.minor.patch version.")
    return tuple(map(int, match.groups()))


def platform_target():
    system = {"Windows": "windows", "Darwin": "macos"}.get(platform.system(), "")
    cpu = {"amd64": "x86_64", "aarch64": "arm64"}.get(platform.machine().lower(), platform.machine().lower())
    if system == "macos" and cpu == "x86_64":
        # Under Rosetta the process architecture can differ from the hardware.
        import subprocess
        try:
            proc = subprocess.run(["/usr/sbin/sysctl", "-n", "hw.optional.arm64"],
                                  capture_output=True, text=True, timeout=2)
            if proc.stdout.strip() == "1":
                cpu = "arm64"
        except (OSError, subprocess.TimeoutExpired):
            pass
    return system, cpu


@dataclass(frozen=True)
class Installer:
    os: str
    arch: str
    name: str
    url: str
    size: int
    sha256: str


@dataclass(frozen=True)
class Update:
    version: str
    notes: str
    installer: Installer | None


def asset_url(tag, name):
    return f"https://github.com/{REPOSITORY}/releases/download/{tag}/{name}"


def installer_name(version, system, arch):
    if (system, arch) not in TARGETS:
        raise ValueError("Unsupported distribution target.")
    return (f"PichAnalysis-{version}-Windows-x86_64-Setup.exe" if system == "windows"
            else f"PichAnalysis-{version}-macOS-{arch}.dmg")


def _allowed(url, hosts):
    location = urlsplit(url)
    return (location.scheme=="https" and location.hostname in hosts
            and location.username is None and location.password is None
            and location.port in {None,443})


class _OfficialRedirects(HTTPRedirectHandler):
    def __init__(self, hosts):
        self.hosts = hosts

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if not _allowed(newurl,self.hosts):
            raise ValueError("Unexpected GitHub redirect.")
        return super().redirect_request(req,fp,code,msg,headers,newurl)


def _request(url, opener):
    allowed = {"github.com", "release-assets.githubusercontent.com", "objects.githubusercontent.com"}
    if url == RELEASES:
        allowed = {"api.github.com"}
    if not _allowed(url,allowed):
        raise ValueError("Unexpected GitHub URL.")
    if opener is urlopen:
        opener=build_opener(_OfficialRedirects(allowed)).open
    stream = opener(Request(url, headers={"User-Agent": "PichAnalysis",
                    "Accept": "application/vnd.github+json" if url == RELEASES else "application/octet-stream"}), timeout=20)
    if not _allowed(stream.geturl(),allowed):
        stream.close()
        raise ValueError("Unexpected GitHub redirect.")
    return stream


def _json(url, opener):
    with _request(url, opener) as stream:
        data = stream.read(2_000_001)
    if len(data) > 2_000_000:
        raise ValueError("Release metadata is too large.")
    return json.loads(data)


def check_for_update(installed, target=None, *, opener=urlopen):
    target = target or platform_target()
    releases = _json(RELEASES, opener)
    if not isinstance(releases, list):
        raise ValueError("Invalid GitHub release metadata.")
    candidates = []
    for release in releases:
        if not isinstance(release, dict) or release.get("draft") is not False or release.get("prerelease") is not False:
            continue
        try:
            version = stable_version(release["tag_name"])
        except (ValueError, KeyError, TypeError):
            continue
        candidates.append((version, release))
    if not candidates:
        return None
    version, release = max(candidates, key=lambda pair: pair[0])
    if version <= stable_version(installed):
        return None
    label = ".".join(map(str, version))
    tag = release["tag_name"]
    assets = {a["name"]: a for a in release["assets"] if a.get("state") == "uploaded"}
    notes = str(release.get("body") or "")
    if MANIFEST not in assets:
        return Update(label, notes, None)
    if assets[MANIFEST]["browser_download_url"] != asset_url(tag, MANIFEST):
        raise ValueError("Unexpected manifest URL.")
    manifest = _json(asset_url(tag, MANIFEST), opener)
    if manifest["schema_version"] != 1 or manifest["version"] != label:
        raise ValueError("Update manifest does not match the release tag.")
    installers = {}
    for row in manifest["installers"]:
        item = Installer(**row)
        key = (item.os, item.arch)
        if key in installers or item.name != installer_name(label, *key):
            raise ValueError("Invalid installer identity.")
        asset = assets.get(item.name, {})
        if (item.url != asset_url(tag, item.name) or asset.get("browser_download_url") != item.url
                or type(item.size) is not int or item.size <= 0 or asset.get("size") != item.size
                or not re.fullmatch(r"[a-f0-9]{64}", item.sha256)
                or (asset.get("digest") and asset["digest"] != "sha256:" + item.sha256)):
            raise ValueError("Installer metadata failed verification.")
        installers[key] = item
    item = installers.get(target)
    if not item and target in {("macos","arm64"),("macos","x86_64")}:
        item = installers.get(("macos","universal"))
    return Update(label, str(manifest.get("notes") or notes), item)


class DownloadCancelled(Exception):
    pass


def installer_matches(path, item):
    try:
        if path.stat().st_size != item.size:
            return False
        return file_sha256(path) == item.sha256
    except OSError:
        return False


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(256 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download_installer(item, folder, *, cancelled, progress, opener=urlopen):
    if item.name in {"", ".", ".."} or any(char in item.name for char in "/\\:"):
        raise ValueError("Invalid installer filename.")
    destination = Path(folder) / item.name
    if destination.exists():
        if installer_matches(destination, item):
            return destination
        raise FileExistsError("A different file already exists. Choose another download folder.")
    fd, temp = tempfile.mkstemp(prefix=".pichanalysis-", suffix=".part", dir=folder)
    try:
        digest = hashlib.sha256()
        done = 0
        with os.fdopen(fd, "wb") as output, _request(item.url, opener) as stream:
            while True:
                if cancelled():
                    raise DownloadCancelled()
                block = stream.read(256 * 1024)
                if not block:
                    break
                done += len(block)
                if done > item.size:
                    raise ValueError("Installer exceeds the published size.")
                output.write(block)
                digest.update(block)
                progress(done, item.size)
        if cancelled():
            raise DownloadCancelled()
        if done != item.size or digest.hexdigest() != item.sha256:
            raise ValueError("Installer size or SHA-256 verification failed.")
        # Create the final name without clobbering files created during download.
        if os.name == "nt":
            os.rename(temp, destination)
        else:
            os.link(temp, destination)
        return destination
    finally:
        Path(temp).unlink(missing_ok=True)
