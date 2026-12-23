"""Portable, validated project lifecycle operations; shared databases are excluded."""
from __future__ import annotations
import hashlib,json,re,shutil,tempfile,zipfile
from datetime import datetime,timezone
from pathlib import Path,PurePosixPath
from .project import PROJECT_DIRECTORIES,Project,ProjectError,open_project

MANIFEST="pichanalysis_backup_manifest.json"
def _valid_name(value):
    value=str(value).strip()
    if not value or value in {".",".."} or re.search(r'[<>:"/\\|?*]',value):raise ProjectError("Enter a valid project name.")
    return value
def _sha(path):
    digest=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):digest.update(block)
    return digest.hexdigest()
def audit_project(project):
    issues=[];config=project.config
    for key in ("original_file","processed_file"):
        value=config.get("input",{}).get(key)
        if value:
            path=Path(value);candidate=path if path.is_absolute() else project.root/path
            if path.is_absolute():issues.append({"kind":"external_reference","field":f"input.{key}","path":str(path)})
            elif not candidate.is_file():issues.append({"kind":"missing_file","field":f"input.{key}","path":value})
    for directory in ("analyses","reports","scripts/runs"):
        if not (project.root/directory).is_dir():issues.append({"kind":"missing_directory","path":directory})
    return issues
def create_backup(project:Project,destination:Path):
    destination=Path(destination)
    if destination.exists():raise ProjectError("Backup destination already exists.")
    files=[]
    for path in sorted(item for item in project.root.rglob("*") if item.is_file()):
        relative=path.relative_to(project.root).as_posix();files.append({"path":relative,"size":path.stat().st_size,"sha256":_sha(path)})
    manifest={"schema_version":1,"application":"PichAnalysis","created_at":datetime.now(timezone.utc).isoformat(),"project_name":project.name,"project_id":project.config.get("experiment",{}).get("id"),"files":files,"excluded":["shared databases","application dependencies","application cache","application preferences"],"audit":audit_project(project)}
    destination.parent.mkdir(parents=True,exist_ok=True)
    part=destination.with_name(destination.name+".part")
    try:
        with zipfile.ZipFile(part,"w",zipfile.ZIP_DEFLATED) as archive:
            for item in files:archive.write(project.root/item["path"],item["path"])
            archive.writestr(MANIFEST,json.dumps(manifest,indent=2)+"\n")
        part.replace(destination)
    except Exception:part.unlink(missing_ok=True);raise
    return destination
def validate_backup(archive_path):
    archive_path=Path(archive_path)
    try:
        with zipfile.ZipFile(archive_path) as archive:
            manifest=json.loads(archive.read(MANIFEST));names=set(archive.namelist())
            if manifest.get("application")!="PichAnalysis" or manifest.get("schema_version")!=1:raise ProjectError("Backup manifest is incompatible.")
            for item in manifest.get("files",[]):
                relative=PurePosixPath(item["path"])
                if relative.is_absolute() or ".." in relative.parts or item["path"] not in names:raise ProjectError("Backup contains an unsafe or missing file path.")
                data=archive.read(item["path"])
                if len(data)!=item["size"] or hashlib.sha256(data).hexdigest()!=item["sha256"]:raise ProjectError(f"Backup integrity check failed: {item['path']}")
            return manifest
    except (OSError,zipfile.BadZipFile,KeyError,json.JSONDecodeError) as error:raise ProjectError(f"Backup is invalid: {error}") from error
def restore_backup(archive_path:Path,parent:Path,project_name:str|None=None):
    manifest=validate_backup(archive_path);name=_valid_name(project_name or manifest["project_name"]);destination=Path(parent)/name
    if destination.exists():raise ProjectError("Restore destination already exists.")
    Path(parent).mkdir(parents=True,exist_ok=True)
    staging=Path(tempfile.mkdtemp(prefix=".pichanalysis-restore-",dir=parent))
    try:
        with zipfile.ZipFile(archive_path) as archive:
            for item in manifest["files"]:
                target=staging/PurePosixPath(item["path"]);target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(archive.read(item["path"]))
        for relative in PROJECT_DIRECTORIES:(staging/relative).mkdir(parents=True,exist_ok=True)
        project=open_project(staging)
        if project_name:project.config["project_name"]=name;project.save()
        staging.replace(destination);return open_project(destination)
    except Exception:
        if staging.is_dir():shutil.rmtree(staging)
        raise
def copy_project(project:Project,parent:Path,new_name:str):
    new_name=_valid_name(new_name);destination=Path(parent)/new_name
    if destination.exists():raise ProjectError("Project destination already exists.")
    shutil.copytree(project.root,destination)
    try:
        copied=open_project(destination);copied.config["project_name"]=new_name;copied.config["copied_from"]=str(project.root);copied.save();return copied
    except Exception:
        shutil.rmtree(destination);raise
def move_project(project:Project,parent:Path,new_name:str|None=None):
    name=_valid_name(new_name or project.name);destination=Path(parent)/name
    if destination.exists():raise ProjectError("Project destination already exists.")
    original=project.root
    shutil.move(str(original),destination)
    try:
        moved=open_project(destination)
        if new_name:moved.config["project_name"]=name;moved.save()
        return moved
    except Exception:
        if destination.exists() and not original.exists():shutil.move(str(destination),original)
        raise
