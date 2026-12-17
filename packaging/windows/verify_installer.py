"""Controlled per-user install, launch, uninstall and reinstall test."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import ctypes
import subprocess
import tempfile
import time
import winreg
from pathlib import Path

from verify_release import verify


def registered_installations() -> list[dict[str, str]]:
    found = []
    key = winreg.OpenKey(winreg.HKEY_CURRENT_USER,
        r"Software\Microsoft\Windows\CurrentVersion\Uninstall")
    with key:
        for index in range(winreg.QueryInfoKey(key)[0]):
            name = winreg.EnumKey(key, index)
            with winreg.OpenKey(key, name) as entry:
                try:
                    display = winreg.QueryValueEx(entry, "DisplayName")[0]
                except FileNotFoundError:
                    continue
                if display == "PichAnalysis":
                    try:
                        location = winreg.QueryValueEx(entry, "InstallLocation")[0]
                    except FileNotFoundError:
                        location = ""
                    found.append({"key": name, "location": location})
    return found


def run_checked(command: list[str], log: Path) -> None:
    result = subprocess.run(command + [f"/LOG={log}"], timeout=240, check=False)
    if result.returncode:
        raise RuntimeError(f"Installer lifecycle command exited {result.returncode}; see {log}")


def shortcut_paths() -> dict[str, Path]:
    def folder(csidl: int) -> Path:
        buffer = ctypes.create_unicode_buffer(32768)
        if ctypes.windll.shell32.SHGetFolderPathW(None, csidl, None, 0, buffer):
            raise RuntimeError(f"Windows shell folder {csidl} is unavailable")
        return Path(buffer.value)
    return {"Desktop": folder(0x10) / "PichAnalysis.lnk",
        "Start Menu": folder(0x02) / "PichAnalysis.lnk"}


def inspect_shortcuts(paths: dict[str, Path]) -> list[dict]:
    script = Path(__file__).with_name("shortcut_properties.ps1")
    process = subprocess.run(("powershell", "-NoProfile", "-File", str(script),
        "-DesktopPath", str(paths["Desktop"]), "-StartMenuPath", str(paths["Start Menu"])),
        capture_output=True, text=True, timeout=30, check=True)
    return json.loads(process.stdout)


def check_shortcuts(paths: dict[str, Path], install_dir: Path) -> list[dict]:
    records = inspect_shortcuts(paths)
    if {item["Name"] for item in records} != {"Desktop", "Start Menu"}:
        raise AssertionError("Shortcut inventory is incomplete")
    exe = install_dir / "PichAnalysis.exe"
    expected_icons = {"Desktop": install_dir / "_internal/branding/icon.ico",
        "Start Menu": exe}
    for item in records:
        if not item.get("Exists"):
            raise AssertionError(f"{item['Name']} shortcut is missing")
        if Path(item["TargetPath"]).resolve() != exe.resolve():
            raise AssertionError(f"{item['Name']} TargetPath is incorrect: {item['TargetPath']}")
        if item["Arguments"]:
            raise AssertionError(f"{item['Name']} has unexpected arguments")
        if Path(item["WorkingDirectory"]).resolve() != install_dir.resolve():
            raise AssertionError(f"{item['Name']} WorkingDirectory is incorrect")
        icon_path, separator, index = item["IconLocation"].rpartition(",")
        if not separator or index.strip() != "0":
            raise AssertionError(f"{item['Name']} IconLocation has no explicit icon index")
        icon = Path(icon_path.strip('"'))
        if icon.resolve() != expected_icons[item["Name"]].resolve() or not icon.is_file():
            raise AssertionError(f"{item['Name']} IconLocation is not the installed PichAnalysis icon")
    return records

def verify_normal_startup(exe: Path, output: Path) -> dict:
    """Exercise the normal GUI path, including the unchanged timed splash, offscreen."""
    error_file = output / "normal-startup-error.txt"
    if error_file.exists():
        error_file.unlink()
    environment = os.environ.copy()
    environment["QT_QPA_PLATFORM"] = "offscreen"
    environment["PICHANALYSIS_BOOT_ERROR_FILE"] = str(error_file)
    process = subprocess.Popen((str(exe),), cwd=output, env=environment)
    try:
        time.sleep(4.2)
        if process.poll() is not None:
            raise AssertionError(f"Normal installed startup exited early: {process.returncode}")
        if error_file.exists():
            raise AssertionError(f"Normal installed startup failed: {error_file.read_text(encoding='utf-8')}")
        return {"status": "passed", "observed_alive_after_seconds": 4.2,
            "bootstrap_error": False, "visual_splash_inspection": "not performed"}
    finally:
        if process.poll() is None:
            process.terminate()
        process.wait(timeout=15)

def verify_installer(installer: Path, output: Path) -> dict:
    installer, output = installer.resolve(), output.resolve()
    if not installer.is_file():
        raise FileNotFoundError(installer)
    existing = registered_installations()
    if existing:
        raise RuntimeError(f"Refusing to overwrite an existing PichAnalysis installation: {existing}")
    output.mkdir(parents=True, exist_ok=True)
    install_dir = output / "Installed App With Spaces"
    project_dir = output / "project-check"
    paths = shortcut_paths()
    backup_dir = output / "shortcut-backups"
    backup_dir.mkdir(exist_ok=True)
    backups = {}
    for name, path in paths.items():
        if path.is_file():
            backup = backup_dir / ("desktop.lnk" if name == "Desktop" else "start-menu.lnk")
            shutil.copy2(path, backup)
            backups[name] = backup
        else:
            backups[name] = None
    base = [str(installer), "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART",
        "/TASKS=desktopicon", f"/DIR={install_dir}"]
    history = []
    try:
        run_checked(base, output / "install-first.log")
        if not (install_dir / "PichAnalysis.exe").is_file():
            raise AssertionError("Installed executable is missing")
        shortcuts = check_shortcuts(paths, install_dir)
        history.append({"phase": "fresh_install", "shortcuts": shortcuts,
            "normal_startup": verify_normal_startup(install_dir / "PichAnalysis.exe", output),
            "smoke": verify(install_dir, project_dir)})
        project = project_dir / "Release Smoke Project" / "project.json"
        if not project.is_file():
            raise AssertionError("External test project was not created")
        uninstaller = install_dir / "unins000.exe"
        if not uninstaller.is_file():
            raise AssertionError("Inno uninstaller is missing")
        run_checked([str(uninstaller), "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"],
            output / "uninstall-first.log")
        if (install_dir / "PichAnalysis.exe").exists() or not project.is_file():
            raise AssertionError("Uninstall failed or removed the external test project")
        if any(path.exists() for path in paths.values()):
            raise AssertionError("Uninstall left a test shortcut behind")
        history.append({"phase": "uninstall", "project_preserved": True,
            "shortcuts_removed": True})
        run_checked(base, output / "install-second.log")
        history.append({"phase": "reinstall", "shortcuts": check_shortcuts(paths, install_dir),
            "smoke": verify(install_dir, project_dir)})
        run_checked(base, output / "install-same-version.log")
        history.append({"phase": "same_version_reinstall",
            "shortcuts": check_shortcuts(paths, install_dir),
            "smoke": verify(install_dir, project_dir)})
        uninstallers = sorted(install_dir.glob("unins*.exe"))
        if not uninstallers:
            raise AssertionError("No Inno uninstaller exists after same-version reinstall")
        run_checked([str(uninstallers[-1]), "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"],
            output / "uninstall-final.log")
        if (install_dir / "PichAnalysis.exe").exists() or not project.is_file():
            raise AssertionError("Final uninstall failed or removed the external test project")
        if any(path.exists() for path in paths.values()):
            raise AssertionError("Final uninstall left a test shortcut behind")
        history.append({"phase": "final_cleanup", "project_preserved": True,
            "shortcuts_removed": True})
        return {"status": "passed", "install_directory": str(install_dir),
            "external_project": str(project.parent), "history": history}
    finally:
        for name, path in paths.items():
            backup = backups[name]
            if backup is not None:
                shutil.copy2(backup, path)
            elif path.exists():
                path.unlink()
        (output / "installer-verification.json").write_text(json.dumps({
            "completed_phases": [item["phase"] for item in history],
            "external_project_exists": (project_dir / "Release Smoke Project" / "project.json").is_file(),
            "installed_executable_exists": (install_dir / "PichAnalysis.exe").is_file(),
            "shortcut_verification": {item["phase"]: item.get("shortcuts")
                for item in history if item.get("shortcuts")},
            "original_shortcuts_restored": True,
        }, indent=2), encoding="utf-8")

def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("installer", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify_installer(args.installer, args.output), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
