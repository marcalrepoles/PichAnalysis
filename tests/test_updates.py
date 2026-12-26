from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import runpy
import sys

import pytest

from pichanalysis.core.updates import (DownloadCancelled, Installer, MANIFEST, RELEASES,
    asset_url, check_for_update, download_installer, installer_matches, installer_name, stable_version)
from pichanalysis.version import __version__


class Response(BytesIO):
    def __init__(self, url, data):
        super().__init__(data)
        self.url = url

    def geturl(self):
        return self.url


def release_fixture(arch="arm64", system="macos"):
    tag = "v0.10.0"
    name = installer_name("0.10.0", system, arch)
    data = b"complete test installer"
    item = Installer(system, arch, name, asset_url(tag,name),len(data),sha256(data).hexdigest())
    manifest = asset_url(tag,MANIFEST)
    release = {"tag_name":tag,"draft":False,"prerelease":False,"assets":[
        {"name":MANIFEST,"state":"uploaded","browser_download_url":manifest},
        {"name":name,"state":"uploaded","browser_download_url":item.url,"size":item.size}]}
    values = {RELEASES:json.dumps([dict(release,tag_name="v9.0.0",prerelease=True),release]).encode(),
              manifest:json.dumps({"schema_version":1,"version":"0.10.0","installers":[vars(item)]}).encode(),
              item.url:data}
    return item, values


def test_stable_version_and_compatible_release():
    assert stable_version("0.10.0") > stable_version("0.2.0")
    item, values = release_fixture()
    opener = lambda request, **_: Response(request.full_url,values[request.full_url])
    assert check_for_update("0.2.0",("macos","arm64"),opener=opener).installer == item
    assert check_for_update("0.2.0",("windows","x86_64"),opener=opener).installer is None
    assert check_for_update("0.10.0",("macos","arm64"),opener=opener) is None
    assert check_for_update("0.11.0",("macos","arm64"),opener=opener) is None
    _, universal = release_fixture("universal")
    assert check_for_update("0.2.0",("macos","x86_64"),
        opener=lambda r,**_:Response(r.full_url,universal[r.full_url])).installer.arch == "universal"


def test_offline_and_invalid_release():
    def offline(*_, **__):
        raise TimeoutError("offline")
    with pytest.raises(TimeoutError):
        check_for_update("0.2.0",opener=offline)
    with pytest.raises(ValueError):
        check_for_update("0.2.0",opener=lambda r,**_:Response(r.full_url,b"{}"))


@pytest.mark.parametrize("system,arch",[("windows","x86_64"),("macos","x86_64")])
def test_exact_architecture_and_reject_mismatched_manifest(system,arch):
    item, values=release_fixture(arch,system)
    opener=lambda request,**_:Response(request.full_url,values[request.full_url])
    assert check_for_update("0.2.0",(system,arch),opener=opener).installer==item
    url=asset_url("v0.10.0",MANIFEST)
    manifest=json.loads(values[url])
    manifest["installers"][0]["url"]="https://example.org/installer"
    values[url]=json.dumps(manifest).encode()
    with pytest.raises(ValueError,match="verification"):
        check_for_update("0.2.0",(system,arch),opener=opener)


def test_download_verifies_and_leaves_user_files_alone(tmp_path):
    item, values = release_fixture()
    project = tmp_path/"project.json"
    project.write_bytes(b"existing project")
    data = values[item.url]
    progress = []
    args = dict(cancelled=lambda:False,progress=lambda *x:progress.append(x))
    for invalid in (data[:-1], bytes(len(data))):
        with pytest.raises(ValueError,match="verification failed"):
            download_installer(item,tmp_path,opener=lambda r,**_:Response(r.full_url,invalid),**args)
        assert list(tmp_path.iterdir()) == [project]
    with pytest.raises(DownloadCancelled):
        download_installer(item,tmp_path,opener=lambda r,**_:Response(r.full_url,data),
                           cancelled=lambda:True,progress=lambda *_:None)
    assert list(tmp_path.iterdir()) == [project]
    downloaded = download_installer(item,tmp_path,opener=lambda r,**_:Response(r.full_url,data),**args)
    assert installer_matches(downloaded,item) and progress[-1] == (item.size,item.size)
    assert project.read_bytes() == b"existing project"


def test_preferences_and_busy_install_guard(tmp_path, monkeypatch):
    monkeypatch.setenv("QT_QPA_PLATFORM","offscreen")
    from PySide6.QtCore import QSettings
    from PySide6.QtWidgets import QApplication, QMainWindow
    from pichanalysis.ui import update_controller

    app = QApplication.instance() or QApplication([])
    settings = QSettings(str(tmp_path/"preferences.ini"),QSettings.Format.IniFormat)
    monkeypatch.setattr(update_controller,"QSettings",lambda *_:settings)
    window = QMainWindow()
    controller = update_controller.UpdateController(window)
    calls = []
    monkeypatch.setattr(controller,"_start",lambda *_:calls.append("check"))
    controller.check()
    controller.check()
    assert calls == ["check"] and settings.value("updates/last_check")
    settings.setValue("updates/automatic",False)
    settings.remove("updates/last_check")
    controller.check()
    controller.check(manual=True)
    assert calls == ["check","check"]
    window._operation_in_progress=lambda:True
    warnings=[]
    monkeypatch.setattr(update_controller.QMessageBox,"information",lambda *args:warnings.append(args[1]))
    controller.install(window,tmp_path/"does-not-exist",release_fixture()[0])
    assert warnings == ["Operation in progress"]
    window.deleteLater()


def test_release_manifest_uses_canonical_version_and_exact_artifact(tmp_path, monkeypatch):
    program = Path(__file__).resolve().parents[1]/"packaging/make_update_manifest.py"
    notes = tmp_path/"notes.md"
    notes.write_text("Release notes",encoding="utf-8")
    name = installer_name(__version__,"windows","x86_64")
    data = b"simulated complete setup file"
    (tmp_path/name).write_bytes(data)
    monkeypatch.setattr(sys,"argv",[str(program),str(tmp_path),"--tag",f"v{__version__}",
                                  "--date","2026-01-01","--notes",str(notes)])
    runpy.run_path(str(program),run_name="__main__")
    manifest=json.loads((tmp_path/MANIFEST).read_text(encoding="utf-8"))
    assert manifest["version"]==__version__
    assert manifest["installers"]==[dict(os="windows",arch="x86_64",name=name,
        url=asset_url(f"v{__version__}",name),size=len(data),sha256=sha256(data).hexdigest())]
