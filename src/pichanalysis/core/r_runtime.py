from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import uuid
import json
from importlib import metadata as package_metadata
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from .external_process import run_external


@dataclass(frozen=True)
class RResult:
    command: tuple[str, ...]
    returncode: int
    stdout: str
    stderr: str


def _version_key(path: Path) -> tuple[int, ...]:
    match = re.search(r"R-(\d+(?:\.\d+)*)", str(path), re.IGNORECASE)
    return tuple(int(part) for part in match.group(1).split(".")) if match else ()


def discover_rscript(configured: str | None = None, *, platform: str | None = None,
                     program_files: str | None = None,
                     which: Callable[[str], str | None] = shutil.which) -> str | None:
    if configured:
        return str(Path(configured)) if Path(configured).is_file() else None
    in_path = which("Rscript")
    if in_path and Path(in_path).is_file():
        return str(Path(in_path))
    current_platform = platform or sys.platform
    if current_platform.startswith("win"):
        root = Path(program_files or os.environ.get("ProgramFiles", r"C:\Program Files")) / "R"
        candidates = [path for path in root.glob("R-*/bin/Rscript.exe") if path.is_file()]
        if candidates:
            return str(max(candidates, key=_version_key))
    if current_platform == "darwin":
        for candidate in (
            Path("/Library/Frameworks/R.framework/Resources/bin/Rscript"),
            Path("/opt/homebrew/bin/Rscript"), Path("/usr/local/bin/Rscript"),
        ):
            if candidate.is_file():
                return str(candidate)
    return None


class RRuntime:
    def __init__(self, configured_executable: str | None = None) -> None:
        self.executable = discover_rscript(configured_executable)
        self.project_root: Path | None = None
        self._custom_armed = False
        self._selection_lock = threading.Lock()

    def set_project(self, root: Path | None) -> None:
        with self._selection_lock:
            self.project_root = Path(root) if root else None
            self._custom_armed = False

    def arm_custom_once(self) -> None:
        from .script_versions import ScriptVersionError, custom_root
        with self._selection_lock:
            if self.project_root is None or not any(custom_root(self.project_root).rglob("*.R")):
                raise ScriptVersionError("Create a custom R script in the active project first.")
            self._custom_armed = True

    def cancel_custom_selection(self) -> None:
        with self._selection_lock:
            self._custom_armed = False

    @property
    def next_script_selection(self) -> str:
        with self._selection_lock:
            return "Custom" if self._custom_armed else "Default"

    @property
    def available(self) -> bool:
        return self.executable is not None

    def command(self, script: Path, *arguments: str) -> tuple[str, ...]:
        if not self.executable:
            raise RuntimeError("Rscript was not found on PATH or in standard installations.")
        return (self.executable, str(Path(script)), *(str(value) for value in arguments))

    def run(self, script: Path, *arguments: str, timeout: int = 60) -> RResult:
        from .resources import r_scripts_dir
        from .script_versions import (materialize, safe_run_id, validate_syntax,
                                      write_snapshot, ScriptVersionError)
        original = Path(script)
        root = r_scripts_dir(required=False)
        managed = original.parent.resolve() == root.resolve() and original.suffix.lower() == ".r"
        if managed and original.name != "00_runtime_test.R":
            with self._selection_lock:
                project = self.project_root
                mode = "Custom" if self._custom_armed else "Default"
                self._custom_armed = False
        else:
            project, mode = None, "Default"
        def execute(selected: Path) -> RResult:
            command = self.command(selected, *arguments)
            try:
                completed = run_external(command, capture_output=True, text=True, encoding="utf-8",
                    errors="replace", timeout=timeout, shell=False)
            except (OSError, subprocess.TimeoutExpired) as error:
                raise RuntimeError(f"Failed to run Rscript: {error}") from error
            stderr = completed.stderr
            if mode == "Custom" and completed.returncode:
                stderr = "Custom R script failed; no default fallback was used. " + stderr
            return RResult(command, completed.returncode, completed.stdout, stderr)
        if not managed or project is None:
            return execute(original)
        with tempfile.TemporaryDirectory(prefix="pichanalysis-r-scripts-") as temporary:
            effective = Path(temporary)
            origin = materialize(root, project, effective, mode)
            if original.name not in origin:
                raise ScriptVersionError("The selected main R script is unavailable.")
            selected = effective / original.name
            if mode == "Custom":
                main_text = selected.read_text(encoding="utf-8")
                applicable = origin[original.name] == "Custom" or any(
                    kind == "Custom" and relative.startswith("lib/") and
                    Path(relative).name in main_text for relative, kind in origin.items())
                if not applicable:
                    raise ScriptVersionError("No Custom script applies to this analysis; no Default fallback was used.")
                for relative, kind in origin.items():
                    if kind == "Custom":
                        validate_syntax(self.executable, effective / relative)
            # The exact copied tree is the execution source and the snapshot source.
            outcome = execute(selected)
            from ..version import __version__
            dependencies = {}
            for name in ("pandas", "numpy", "scipy", "statsmodels", "PySide6"):
                try:
                    dependencies[name] = package_metadata.version(name)
                except package_metadata.PackageNotFoundError:
                    dependencies[name] = None
            environment = {"pichanalysis": __version__, "python": sys.version.split()[0],
                "r": self.version(), "dependencies": dependencies}
            execution = project / "scripts" / "executions" / uuid.uuid4().hex
            write_snapshot(execution, effective, original.name, origin, mode, tuple(map(str, arguments)), environment)
            run_id = safe_run_id(tuple(map(str, arguments)))
            if "--provenance" in arguments:
                index = arguments.index("--provenance")
                if index + 1 < len(arguments):
                    candidate = Path(arguments[index + 1])
                    if candidate.resolve().is_relative_to(project.resolve()) and candidate.is_dir():
                        write_snapshot(candidate, effective, original.name, origin, mode, tuple(map(str, arguments)), environment)
            elif run_id:
                suffix = original.stem.split("_", 1)[-1]
                candidate = project / "scripts" / "runs" / f"{run_id}_{suffix}"
                if candidate.is_dir() and not (candidate / "script_provenance.json").exists():
                    write_snapshot(candidate, effective, original.name, origin, mode, tuple(map(str, arguments)), environment)
            if "--run" in arguments:
                index = arguments.index("--run")
                if index + 1 < len(arguments):
                    candidate = Path(arguments[index + 1])
                    if candidate.resolve().is_relative_to(project.resolve()) and candidate.is_dir():
                        (candidate / "script_execution.json").write_text(json.dumps({
                            "selection": mode, "snapshot": str(execution),
                            "scientific_validation": "Not established for custom scripts" if mode == "Custom" else "Default scripts"}, indent=2), encoding="utf-8")
            if run_id and "--output" in arguments:
                index = arguments.index("--output")
                if index + 1 < len(arguments):
                    output_root = Path(arguments[index + 1])
                    candidate = output_root / "runs" / run_id
                    if candidate.resolve().is_relative_to(project.resolve()) and candidate.is_dir():
                        (candidate / "script_execution.json").write_text(json.dumps({
                            "selection": mode, "snapshot": str(execution),
                            "scientific_validation": "Not established for custom scripts" if mode == "Custom" else "Default scripts"}, indent=2), encoding="utf-8")
            return outcome

    def version(self) -> str | None:
        if not self.executable:
            return None
        try:
            completed = run_external((self.executable, "--version"), capture_output=True,
                text=True, encoding="utf-8", errors="replace", timeout=10,
                shell=False)
        except (OSError, subprocess.TimeoutExpired):
            return None
        output = (completed.stdout or completed.stderr).strip()
        return output.splitlines()[0] if output else None
