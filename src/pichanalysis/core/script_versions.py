"""Project-scoped R script versions and immutable execution snapshots."""
from __future__ import annotations

import difflib
import hashlib
import json
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

from .external_process import run_external


class ScriptVersionError(ValueError):
    pass


def relative_name(name: str) -> Path:
    path = Path(name)
    if path.is_absolute() or path.suffix.lower() != ".r" or any(part in {".", ".."} for part in path.parts):
        raise ScriptVersionError("Invalid relative R script path.")
    if len(path.parts) > 2 or len(path.parts) == 2 and path.parts[0] != "lib":
        raise ScriptVersionError("Custom scripts must be at the top level or in lib/.")
    return path


def custom_root(project_root: Path) -> Path:
    return Path(project_root) / "scripts" / "custom"


def custom_path(project_root: Path, name: str) -> Path:
    return custom_root(project_root) / relative_name(name)


def source_paths(default_root: Path, project_root: Path | None = None) -> dict[str, list[tuple[str, Path]]]:
    defaults = [("Default", path) for path in sorted(Path(default_root).rglob("*.R"))
                if path.parent == default_root or path.parent == default_root / "lib"]
    custom = ([("Custom", path) for path in sorted(custom_root(project_root).rglob("*.R"))]
        if project_root and custom_root(project_root).is_dir() else [])
    snapshot_root = Path(project_root) / "scripts" / "runs" if project_root else None
    snapshots = ([("Snapshot", path) for path in sorted(snapshot_root.rglob("*.R"))]
        if snapshot_root and snapshot_root.is_dir() else [])
    execution_root = Path(project_root) / "scripts" / "executions" if project_root else None
    if execution_root and execution_root.is_dir():
        snapshots += [("Snapshot", path) for path in sorted(execution_root.rglob("*.R"))]
    return {"Default": defaults, "Custom": custom, "Snapshot": snapshots}


def create_custom(default_root: Path, project_root: Path, name: str) -> Path:
    relative = relative_name(name)
    source = Path(default_root) / relative
    target = custom_path(project_root, name)
    if not source.is_file():
        raise ScriptVersionError("Default script is unavailable.")
    if target.exists():
        raise ScriptVersionError("Custom version already exists.")
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    return target


def save_custom(project_root: Path, name: str, content: str) -> Path:
    target = custom_path(project_root, name)
    if not target.is_file():
        raise ScriptVersionError("Create or import a custom version first.")
    temporary = target.with_suffix(".R.part")
    temporary.write_text(content, encoding="utf-8")
    temporary.replace(target)
    return target


def import_custom(project_root: Path, name: str, source: Path) -> Path:
    target = custom_path(project_root, name)
    if not Path(source).is_file() or Path(source).suffix.lower() != ".r":
        raise ScriptVersionError("Select an existing R script.")
    if target.exists():
        raise ScriptVersionError("Custom version already exists; edit it explicitly.")
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    return target


def compare_default(default_root: Path, project_root: Path, name: str) -> str:
    relative = relative_name(name)
    default = (Path(default_root) / relative).read_text(encoding="utf-8").splitlines(keepends=True)
    custom = custom_path(project_root, name).read_text(encoding="utf-8").splitlines(keepends=True)
    return "".join(difflib.unified_diff(default, custom, fromfile="Default/" + name,
                                        tofile="Custom/" + name))


def delete_custom(project_root: Path, name: str) -> None:
    target = custom_path(project_root, name)
    if not target.is_file():
        raise ScriptVersionError("Custom version is unavailable.")
    target.unlink()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_syntax(rscript: str | None, path: Path) -> None:
    if not rscript:
        raise ScriptVersionError("Rscript is required to validate custom R syntax.")
    try:
        result = run_external((str(rscript), "-e", "parse(file=commandArgs(TRUE)[1])", str(path)),
                              capture_output=True, text=True, encoding="utf-8", errors="replace",
                              timeout=30, shell=False)
    except (OSError, subprocess.TimeoutExpired) as error:
        raise ScriptVersionError(f"R syntax check failed: {error}") from error
    if result.returncode:
        raise ScriptVersionError("R syntax check failed (parse only): " + (result.stderr or result.stdout))


def materialize(default_root: Path, project_root: Path, destination: Path, mode: str) -> dict[str, str]:
    """Copy the complete effective script tree; never mutate defaults or custom."""
    if mode not in {"Default", "Custom"}:
        raise ScriptVersionError("Unknown script selection.")
    chosen = {}
    for path in sorted(Path(default_root).rglob("*.R")):
        if path.parent != default_root and path.parent != default_root / "lib":
            continue
        chosen[path.relative_to(default_root).as_posix()] = ("Default", path)
    if mode == "Custom":
        custom = custom_root(project_root)
        if not custom.is_dir():
            raise ScriptVersionError("This project has no custom scripts.")
        for path in sorted(custom.rglob("*.R")):
            relative = path.relative_to(custom).as_posix()
            relative_name(relative)
            chosen[relative] = ("Custom", path)
        if not any(origin == "Custom" for origin, _ in chosen.values()):
            raise ScriptVersionError("This project has no custom scripts.")
    origin = {}
    for relative, (kind, source) in chosen.items():
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)
        origin[relative] = kind
    return origin


def write_snapshot(destination: Path, effective_root: Path, main_name: str,
                   origin: dict[str, str], mode: str, args: tuple[str, ...],
                   environment: dict | None = None) -> Path:
    destination.mkdir(parents=True, exist_ok=True)
    scripts = destination / "effective_scripts"
    if scripts.exists():
        raise ScriptVersionError("Execution script snapshot already exists.")
    shutil.copytree(effective_root, scripts)
    items = {relative: {"origin": kind, "sha256": sha256(scripts / relative)}
             for relative, kind in sorted(origin.items())}
    manifest = {"created_at": datetime.now(timezone.utc).isoformat(),
                "selection": mode, "scientific_validation": "Not established for custom scripts" if mode == "Custom" else "Default scripts",
                "main_script": main_name, "arguments": list(args), "files": items,
                "environment": environment or {}}
    path = destination / "script_provenance.json"
    path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return path


def safe_run_id(args: tuple[str, ...]) -> str | None:
    for flag in ("--run-id",):
        if flag in args and args.index(flag) + 1 < len(args):
            value = args[args.index(flag) + 1]
            if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,100}", value):
                return value
    return None
