"""macOS windowed app specification; execute only on macOS."""

from pathlib import Path
import runpy

ROOT = Path(SPECPATH).resolve().parents[1]
version = runpy.run_path(str(ROOT / "src/pichanalysis/version.py"))["__version__"]
datas = [(str(path), "r_scripts") for path in sorted((ROOT / "r_scripts").glob("*.R"))]
datas += [(str(path), "r_scripts/lib") for path in sorted((ROOT / "r_scripts" / "lib").glob("*.R"))]
datas += [(str(ROOT / "docs" / name), "docs")
          for name in ("installation-windows.md", "installation-macos.md", "runtime-dependencies.md")]
release_notes = ROOT / "docs" / "releases" / f"{version}.md"
if release_notes.is_file():
    datas.append((str(release_notes), "docs/releases"))
datas += [(str(ROOT / "THIRD_PARTY_NOTICES.txt"), ".")]
datas += [(str(ROOT / name), "branding") for name in ("icon.ico", "splash.png")]
datas.append((str(ROOT / "src/pichanalysis/ui/icons"), "pichanalysis/ui/icons"))

a = Analysis([str(ROOT / "packaging" / "windows" / "launcher.py")],
    pathex=[str(ROOT / "src")], binaries=[], datas=datas, hiddenimports=[],
    hookspath=[], hooksconfig={}, runtime_hooks=[], excludes=["PyQt5", "PyQt6", "pytest"], noarchive=False)
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="PichAnalysis",
    debug=False, bootloader_ignore_signals=False, strip=False, upx=False,
    console=False, target_arch=None)
coll = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False, name="PichAnalysis")
app = BUNDLE(coll, name="PichAnalysis.app", icon=None, bundle_identifier="org.pichanalysis.app",
    version=version, info_plist={"CFBundleVersion":version})
