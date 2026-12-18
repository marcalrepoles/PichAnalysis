"""Project custom R scripts, execution selection and historical provenance."""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from pichanalysis.core import resources
from pichanalysis.core.r_runtime import RRuntime
from pichanalysis.core.script_versions import (ScriptVersionError, compare_default,
    create_custom, custom_path, delete_custom, import_custom, materialize,
    relative_name, save_custom, sha256, source_paths, validate_syntax)


def fixture_tree(tmp_path):
    defaults = tmp_path / "defaults"; (defaults / "lib").mkdir(parents=True)
    script = defaults / "01_controlled.R"
    script.write_text("args <- commandArgs(TRUE)\n"
        "entry <- sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])\n"
        "source(file.path(dirname(entry), 'lib', 'helper.R'))\n"
        "writeLines(value(), args[1])\n", encoding="utf-8")
    (defaults / "lib/helper.R").write_text("value <- function() 'default'\n", encoding="utf-8")
    project = tmp_path / "project"; project.mkdir()
    return defaults, project, script


def test_create_edit_compare_restore_import_export_and_isolation(tmp_path):
    defaults, project, _ = fixture_tree(tmp_path)
    other = tmp_path / "other"; other.mkdir()
    original = sha256(defaults / "lib/helper.R")
    custom = create_custom(defaults, project, "lib/helper.R")
    save_custom(project, "lib/helper.R", "value <- function() 'custom'\n")
    assert "+value <- function() 'custom'" in compare_default(defaults, project, "lib/helper.R")
    assert sha256(defaults / "lib/helper.R") == original
    assert not custom_path(other, "lib/helper.R").exists()
    exported = tmp_path / "export.R"; shutil.copy2(custom, exported)
    assert exported.read_text() == custom.read_text()
    save_custom(project, "lib/helper.R", (defaults / "lib/helper.R").read_text())
    assert compare_default(defaults, project, "lib/helper.R") == ""
    delete_custom(project, "lib/helper.R")
    assert not custom.exists()
    imported = import_custom(project, "lib/helper.R", exported)
    assert imported.read_text() == exported.read_text()
    assert [kind for kind, _ in source_paths(defaults, project)["Custom"]] == ["Custom"]
    runtime = RRuntime(); runtime.set_project(project); runtime.arm_custom_once()
    runtime.set_project(other)
    assert runtime.next_script_selection == "Default"
    with pytest.raises(ScriptVersionError): relative_name("../outside.R")
    with pytest.raises(ScriptVersionError): import_custom(project, "lib/helper.R", exported)


def test_custom_auxiliary_execution_and_immutable_snapshot(tmp_path, monkeypatch):
    defaults, project, script = fixture_tree(tmp_path)
    monkeypatch.setattr(resources, "r_scripts_dir", lambda required=False: defaults)
    runtime = RRuntime()
    if not runtime.available: pytest.skip("Rscript unavailable")
    runtime.set_project(project)
    custom = create_custom(defaults, project, "lib/helper.R")
    save_custom(project, "lib/helper.R", "value <- function() 'custom'\n")
    runtime.arm_custom_once()
    assert runtime.next_script_selection == "Custom"
    custom_output = tmp_path / "custom.txt"
    result = runtime.run(script, str(custom_output))
    assert result.returncode == 0, result.stderr
    assert custom_output.read_text() == "custom\n"
    assert runtime.next_script_selection == "Default"
    executions = sorted((project / "scripts/executions").iterdir())
    assert len(executions) == 1
    manifest = json.loads((executions[0] / "script_provenance.json").read_text())
    assert manifest["selection"] == "Custom"
    assert manifest["files"]["01_controlled.R"]["origin"] == "Default"
    assert manifest["files"]["lib/helper.R"]["origin"] == "Custom"
    frozen = executions[0] / "effective_scripts/lib/helper.R"
    frozen_hash = sha256(frozen)
    save_custom(project, "lib/helper.R", "value <- function() 'later'\n")
    assert sha256(frozen) == frozen_hash and frozen.read_text().endswith("'custom'\n")
    default_output = tmp_path / "default.txt"
    result = runtime.run(script, str(default_output))
    assert result.returncode == 0, result.stderr
    assert default_output.read_text() == "default\n"
    create_custom(defaults, project, "01_controlled.R")
    save_custom(project, "01_controlled.R", script.read_text().replace(
        "writeLines(value(), args[1])", "writeLines('main-custom', args[1])"))
    runtime.arm_custom_once()
    main_output = tmp_path / "main-custom.txt"
    result = runtime.run(script, str(main_output))
    assert result.returncode == 0, result.stderr
    assert main_output.read_text() == "main-custom\n"
    latest = max((project / "scripts/executions").iterdir(), key=lambda path: path.stat().st_mtime_ns)
    latest_manifest = json.loads((latest / "script_provenance.json").read_text())
    assert latest_manifest["files"]["01_controlled.R"]["origin"] == "Custom"
    run_root = project / "analyses/Test/runs/one"; run_root.mkdir(parents=True)
    run_script = defaults / "02_run.R"
    run_script.write_text("args <- commandArgs(TRUE)\n"
        "entry <- sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])\n"
        "source(file.path(dirname(entry), 'lib', 'helper.R'))\n"
        "writeLines(value(), file.path(args[2], 'value.txt'))\n", encoding="utf-8")
    result = runtime.run(run_script, "--run", str(run_root))
    assert result.returncode == 0, result.stderr
    sidecar = json.loads((run_root / "script_execution.json").read_text())
    assert sidecar["selection"] == "Default"


def test_invalid_custom_syntax_never_falls_back(tmp_path, monkeypatch):
    defaults, project, script = fixture_tree(tmp_path)
    monkeypatch.setattr(resources, "r_scripts_dir", lambda required=False: defaults)
    runtime = RRuntime()
    if not runtime.available: pytest.skip("Rscript unavailable")
    runtime.set_project(project)
    create_custom(defaults, project, "lib/helper.R")
    save_custom(project, "lib/helper.R", "value <- function(\n")
    with pytest.raises(ScriptVersionError, match="syntax"):
        validate_syntax(runtime.executable, custom_path(project, "lib/helper.R"))
    runtime.arm_custom_once()
    output = tmp_path / "invalid.txt"
    with pytest.raises(ScriptVersionError, match="syntax"):
        runtime.run(script, str(output))
    assert not output.exists()
    assert runtime.next_script_selection == "Default"


def test_default_and_snapshot_are_read_only_in_page(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    from pichanalysis.ui.scripts_page import ScriptsPage
    defaults, project, script = fixture_tree(tmp_path)
    app = QApplication.instance() or QApplication([])
    page = ScriptsPage(defaults, RRuntime())
    page.set_project_scripts(project / "scripts/runs")
    assert page.script_view.isReadOnly()
    assert page.script_picker.findText("01_controlled.R") >= 0
    snapshot = project / "scripts/runs/old/lib/helper.R"
    snapshot.parent.mkdir(parents=True)
    snapshot.write_text("value <- function() 'historical'\n")
    page.category.setCurrentText("Snapshot")
    assert page.script_picker.findText("runs/old/lib/helper.R") >= 0
    assert page.script_view.isReadOnly()
    page.close()
