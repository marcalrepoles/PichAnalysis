from __future__ import annotations
import csv,hashlib,json,os,re,shutil
from datetime import datetime,timezone
from pathlib import Path
from .database_registry import DatabaseState
from .databases.reactome import BASE_URL,CORE_FILES,DATA_LICENSE,DIAGRAM_ARCHIVE,DIAGRAM_LICENSE,DIAGRAM_URL,ReactomeDownloadCancelled,safe_extract_tar
from .reactome_interactive import INTERACTIVE_LICENSE,validate_pair,sha256

def _now():return datetime.now(timezone.utc).isoformat()
def _sha(path:Path):
 h=hashlib.sha256()
 with path.open("rb") as f:
  while chunk:=f.read(1024*1024):h.update(chunk)
 return h.hexdigest()
def _rows(path:Path):return [x.split("\t") for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]
def validate_reactome_core(raw:Path)->None:
 for name in CORE_FILES:
  path=raw/name
  if not path.is_file() or not path.stat().st_size:raise ValueError(f"Missing or empty Reactome file: {name}")
  rows=_rows(path)
  if name=="ReactomePathways.txt" and not any(len(r)>=3 and r[0].startswith("R-HSA-") and r[1] and "Homo sapiens" in r[2] for r in rows):raise ValueError(f"Invalid Reactome structure: {name}")
  if name=="ReactomePathwaysRelation.txt" and not any(len(r)>=2 and r[0].startswith("R-") and r[1].startswith("R-") for r in rows):raise ValueError(f"Invalid Reactome structure: {name}")
  if name in {"UniProt2Reactome.txt","NCBI2Reactome.txt"} and not any(len(r)>=2 and r[0] and r[1].startswith("R-HSA-") for r in rows):raise ValueError(f"Invalid Reactome structure: {name}")
  if name=="humanPathwaysWithDiagrams.txt" and not any(any(v.startswith("R-HSA-") for v in r) for r in rows):raise ValueError(f"Invalid Reactome structure: {name}")
  if name=="pathway2summation.txt" and not any(len(r)>=2 and r[0].startswith("R-HSA-") and r[1] for r in rows):raise ValueError(f"Invalid Reactome structure: {name}")

class ReactomeDatabase:
 def __init__(self,root:Path):
  self.root=Path(root)/"reactome"/"human";self.snapshots=self.root/"snapshots";self.active_pointer=self.root/"active_snapshot.json"
 def create_staging_snapshot(self)->Path:
  base=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
  for attempt in range(100):
   sid=base if attempt==0 else f"{base}-{attempt}"
   snap=self.snapshots/sid
   try:(snap/"raw").mkdir(parents=True)
   except FileExistsError:continue
   self._write_manifest(snap,{"database":"Reactome","organism_name":"Homo sapiens","tax_id":"9606","reactome_species_prefix":"R-HSA-","snapshot_id":sid,"release_version":"unknown","status":DatabaseState.INCOMPLETE,"download_started_at":_now(),"download_completed_at":None,"source":BASE_URL,"data_license":DATA_LICENSE,"files":[],"components":{"core":{"status":DatabaseState.INCOMPLETE}}});return snap
  raise RuntimeError("Unable to allocate a unique Reactome snapshot directory.")
 def create_diagram_staging(self)->Path:
  active=self.active_snapshot()
  if active is None:raise RuntimeError("Reactome Core Data must be installed before diagrams.")
  snap=self.create_staging_snapshot();shutil.rmtree(snap/"raw");shutil.copytree(active/"raw",snap/"raw");old=self.manifest(active);m=self.manifest(snap)
  for key in ("release_version","retrieved_at","files"):m[key]=old.get(key,m.get(key))
  m["components"]={"core":{"status":DatabaseState.READY},"diagrams":{"status":DatabaseState.INCOMPLETE,"license":DIAGRAM_LICENSE}};(snap/"archives").mkdir();self._write_manifest(snap,m);return snap
 def create_interactive_staging(self)->Path:
  active=self.active_snapshot()
  if active is None:raise RuntimeError("Reactome Core Data must be installed before interactive pathway resources.")
  snap=self.create_staging_snapshot();shutil.rmtree(snap/"raw");shutil.copytree(active/"raw",snap/"raw")
  for name in ("diagrams","diagram_index.csv"):
   source=active/name
   if source.is_dir():shutil.copytree(source,snap/name)
   elif source.is_file():shutil.copy2(source,snap/name)
  old=self.manifest(active);m=self.manifest(snap)
  for key in ("release_version","retrieved_at","files"):m[key]=old.get(key,m.get(key))
  m["components"]=dict(old.get("components",{}));m["components"]["core"]={"status":DatabaseState.READY};m["components"]["interactive"]={"status":DatabaseState.INCOMPLETE,"license":INTERACTIVE_LICENSE,"download_size":"Unknown","estimated_storage":"Unknown"}
  (snap/"interactive").mkdir();self._write_manifest(snap,m);return snap
 def finalize_interactive(self,snap:Path,source_records:list[dict]|None=None)->Path:
  snap=Path(snap);release=str(self.manifest(snap).get("release_version") or "")
  if not release or release=="unknown":raise ValueError("Reactome release is unknown; interactive resources cannot be version-locked.")
  root=snap/"interactive";rows=[];files=[]
  for layout in sorted(root.glob("R-HSA-*.json")):
   if layout.name.endswith(".graph.json"):continue
   stable_id=layout.stem;graph=root/f"{stable_id}.graph.json"
   if not graph.is_file():raise ValueError(f"Missing Reactome graph JSON for {stable_id}.")
   model=validate_pair(layout,graph,stable_id)
   rows.append((stable_id,layout.name,graph.name,len(model.nodes),len(model.edges),len(model.graph_nodes),len(model.graph_events)))
   for path in (layout,graph):files.append({"filename":path.name,"relative_path":path.relative_to(snap).as_posix(),"size":path.stat().st_size,"sha256":sha256(path),"source_url":next((x.get("source_url",x.get("source","")) for x in source_records or [] if x.get("name")==path.name),"")})
  if not rows:raise ValueError("No valid Homo sapiens Reactome interactive pathway pairs were found.")
  index=snap/"interactive_index.csv";part=index.with_name(index.name+".part")
  with part.open("w",newline="",encoding="utf-8") as stream:writer=csv.writer(stream);writer.writerow(("stable_id","layout","graph","layout_nodes","layout_edges","graph_nodes","graph_events"));writer.writerows(rows)
  os.replace(part,index);completed=_now();total=sum(item["size"] for item in files);m=self.manifest(snap);m.update(status=DatabaseState.READY,download_completed_at=completed);m.setdefault("components",{})["interactive"]={"status":DatabaseState.READY,"release_version":release,"organism":"Homo sapiens","tax_id":"9606","license":INTERACTIVE_LICENSE,"source_base_url":f"https://reactome.org/download/{release}/diagram/","retrieved_at":completed,"pair_count":len(rows),"installed_size":total,"download_size":total,"index":"interactive_index.csv","files":files};self._write_manifest(snap,m);self._atomic_json(self.active_pointer,{"snapshot_id":snap.name,"activated_at":completed});return snap
 def install_interactive_from_directory(self,source:Path)->Path:
  snap=self.create_interactive_staging()
  try:
   for path in Path(source).glob("R-HSA-*.json"):shutil.copy2(path,snap/"interactive"/path.name)
   return self.finalize_interactive(snap)
  except Exception as error:self.mark_component_error(snap,"interactive",str(error));raise
 def remove_interactive(self)->Path:
  active=self.active_snapshot()
  if active is None:raise RuntimeError("Reactome Core Data is not installed.")
  snap=self.create_staging_snapshot();shutil.rmtree(snap/"raw");shutil.copytree(active/"raw",snap/"raw")
  for name in ("diagrams","diagram_index.csv"):
   source=active/name
   if source.is_dir():shutil.copytree(source,snap/name)
   elif source.is_file():shutil.copy2(source,snap/name)
  old=self.manifest(active);m=self.manifest(snap)
  for key in ("release_version","retrieved_at","files"):m[key]=old.get(key,m.get(key))
  m["components"]={key:value for key,value in old.get("components",{}).items() if key!="interactive"};m["components"]["core"]={"status":DatabaseState.READY};m.update(status=DatabaseState.READY,download_completed_at=_now())
  self._write_manifest(snap,m);self._atomic_json(self.active_pointer,{"snapshot_id":snap.name,"activated_at":_now()});return snap
 def install_from_directory(self,source:Path)->Path:
  snap=self.create_staging_snapshot();raw=snap/"raw"
  try:
   for name in CORE_FILES:shutil.copy2(Path(source)/name,raw/name)
   return self.finalize_snapshot(snap)
  except Exception as e:
   if self.manifest(snap).get("status")!=DatabaseState.ERROR:self.mark_error(snap,str(e))
   raise
 def finalize_snapshot(self,snap:Path)->Path:
  try:
   raw=Path(snap)/"raw";validate_reactome_core(raw);files=[{"filename":n,"size":(raw/n).stat().st_size,"sha256":_sha(raw/n),"source_url":f"{BASE_URL}/{n}"} for n in CORE_FILES]
   completed=_now();m=self.manifest(snap);m.update(status=DatabaseState.READY,download_completed_at=completed,retrieved_at=completed,files=files);m["components"]={"core":{"status":DatabaseState.READY}};self._write_manifest(snap,m);self._atomic_json(self.active_pointer,{"snapshot_id":Path(snap).name,"activated_at":completed});return Path(snap)
  except Exception as e:
   self.mark_error(Path(snap),str(e));raise
 def install_diagrams(self,snap:Path,archive:Path,archive_info=None,progress=None,cancel_requested=None)->Path:
  try:
   validate_reactome_core(Path(snap)/"raw");diagrams=Path(snap)/"diagrams";safe_extract_tar(Path(archive),diagrams,progress,cancel_requested)
   if cancel_requested and cancel_requested():raise ReactomeDownloadCancelled("Reactome diagram installation was canceled.")
   if progress:progress(0,0,"__INDEXING__")
   selected={}
   for path in sorted(diagrams.rglob("*.png"),key=lambda p:p.as_posix().casefold()):
    match=re.search(r"R-HSA-\d+",path.name,re.I)
    if match:selected.setdefault(match.group(0).upper(),path.relative_to(diagrams).as_posix())
   rows=sorted(selected.items())
   if progress:progress(len(rows),len(rows),"__INDEXED__")
   if not rows:raise ValueError("Reactome diagram archive contains no human R-HSA PNG diagrams.")
   index=Path(snap)/"diagram_index.csv";part=index.with_name(index.name+".part")
   with part.open("w",newline="",encoding="utf-8") as stream:writer=csv.writer(stream);writer.writerow(("Reactome_ID","relative_path"));writer.writerows(rows)
   os.replace(part,index);completed=_now();info=dict(archive_info or {});source=info.get("source",DIAGRAM_URL);info.update({"component":"diagrams","source":source,"source_url":source,"archive":DIAGRAM_ARCHIVE,"archive_filename":DIAGRAM_ARCHIVE,"size":Path(archive).stat().st_size,"sha256":info.get("sha256",_sha(Path(archive))),"retrieved_at":completed,"license":DIAGRAM_LICENSE,"status":DatabaseState.READY,"diagram_count":len(rows),"index":"diagram_index.csv"});m=self.manifest(snap);m.update(status=DatabaseState.READY,download_completed_at=completed);m.setdefault("components",{})["core"]={"status":DatabaseState.READY};m["components"]["diagrams"]=info;self._write_manifest(Path(snap),m);self._atomic_json(self.active_pointer,{"snapshot_id":Path(snap).name,"activated_at":completed});return Path(snap)
  except Exception as e:
   self.mark_component_error(Path(snap),"diagrams",str(e));raise
 def mark_component_error(self,snap:Path,component:str,message:str)->None:
  m=self.manifest(snap);m.update(status=DatabaseState.ERROR,last_error=message);m.setdefault("components",{}).setdefault(component,{});m["components"][component].update(status=DatabaseState.ERROR,last_error=message);self._write_manifest(snap,m)
 def mark_error(self,snap:Path,message:str)->None:
  m=self.manifest(snap);m.update(status=DatabaseState.ERROR,last_error=message);self._write_manifest(snap,m)
 def mark_downloading(self,snap:Path,component="core")->None:
  m=self.manifest(snap);m.update(status=DatabaseState.DOWNLOADING);m.setdefault("components",{}).setdefault(component,{})["status"]=DatabaseState.DOWNLOADING;self._write_manifest(snap,m)
 def mark_incomplete(self,snap:Path,component="core")->None:
  m=self.manifest(snap);m.update(status=DatabaseState.INCOMPLETE);m.setdefault("components",{}).setdefault(component,{})["status"]=DatabaseState.INCOMPLETE;self._write_manifest(snap,m)
 def state(self):
  if self.is_core_ready():return DatabaseState.READY
  manifests=sorted(self.snapshots.glob("*/manifest.json"),reverse=True) if self.snapshots.exists() else []
  if not manifests:return DatabaseState.NOT_INSTALLED
  try:
   state=DatabaseState(json.loads(manifests[0].read_text(encoding="utf-8")).get("status",DatabaseState.ERROR))
   return DatabaseState.INCOMPLETE if state==DatabaseState.CANCELLED else state
  except (OSError,ValueError,json.JSONDecodeError):return DatabaseState.ERROR
 def active_snapshot(self):
  try:
   snap=self.snapshots/json.loads(self.active_pointer.read_text(encoding="utf-8"))["snapshot_id"]
   return snap if self.manifest(snap).get("status")==DatabaseState.READY else None
  except (OSError,KeyError,json.JSONDecodeError):return None
 def is_core_ready(self):return self.active_snapshot() is not None
 def is_diagrams_ready(self):return self.diagram_manifest().get("status")==DatabaseState.READY and bool(self.diagram_index())
 def diagram_state(self):
  if self.is_diagrams_ready():return DatabaseState.READY
  if self.active_snapshot():
   status=self.diagram_manifest().get("status",DatabaseState.NOT_INSTALLED)
   return DatabaseState.INCOMPLETE if status==DatabaseState.READY else status
  manifests=sorted(self.snapshots.glob("*/manifest.json"),reverse=True) if self.snapshots.exists() else []
  for path in manifests:
   try:
    component=json.loads(path.read_text(encoding="utf-8")).get("components",{}).get("diagrams")
    if component:return component.get("status",DatabaseState.INCOMPLETE)
   except (OSError,json.JSONDecodeError):pass
  return DatabaseState.NOT_INSTALLED
 def diagram_manifest(self,snapshot=None):return self.manifest(snapshot).get("components",{}).get("diagrams",{})
 def interactive_manifest(self,snapshot:Path|None=None):return self.manifest(snapshot).get("components",{}).get("interactive",{})
 def is_interactive_ready(self,snapshot:Path|None=None):return self.interactive_manifest(snapshot).get("status")==DatabaseState.READY
 def interactive_index(self,snapshot:Path|None=None):
  snap=snapshot or self.active_snapshot();index=snap/"interactive_index.csv" if snap else None
  if not index or not index.is_file():return {}
  try:
   with index.open(newline="",encoding="utf-8") as stream:return {row["stable_id"]:row for row in csv.DictReader(stream)}
  except (OSError,KeyError,csv.Error):return {}
 def interactive_paths(self,stable_id:str,snapshot:Path|None=None):
  snap=snapshot or self.active_snapshot();row=self.interactive_index(snap).get(str(stable_id).upper())
  if not snap or not row:return None
  root=(snap/"interactive").resolve();layout=(root/row["layout"]).resolve();graph=(root/row["graph"]).resolve()
  return (layout,graph) if layout.is_file() and graph.is_file() and root in layout.parents and root in graph.parents else None
 def verify_interactive(self,snapshot:Path|None=None):
  snap=snapshot or self.active_snapshot();component=self.interactive_manifest(snap)
  if not snap or component.get("status")!=DatabaseState.READY:return False
  for item in component.get("files",[]):
   path=snap/item.get("relative_path","")
   if not path.is_file() or sha256(path)!=item.get("sha256"):return False
  for stable_id in self.interactive_index(snap):
   paths=self.interactive_paths(stable_id,snap)
   if not paths:return False
   validate_pair(paths[0],paths[1],stable_id)
  return True
 def diagram_index(self,snapshot=None):
  snap=snapshot or self.active_snapshot();index=snap/"diagram_index.csv" if snap else None
  if not index or not index.is_file():return {}
  try:
   with index.open(newline="",encoding="utf-8") as stream:return {row["Reactome_ID"]:row["relative_path"] for row in csv.DictReader(stream)}
  except (OSError,KeyError,csv.Error):return {}
 def diagram_path(self,reactome_id:str,snapshot=None):
  snap=snapshot or self.active_snapshot();relative=self.diagram_index(snap).get(str(reactome_id).strip().upper())
  if not snap or not relative:return None
  root=(snap/"diagrams").resolve();path=(root/relative).resolve();return path if path.is_file() and root in path.parents else None
 def has_diagram(self,reactome_id:str):return self.diagram_path(reactome_id) is not None
 def manifest(self,snapshot:Path|None=None):
  try:return json.loads(((snapshot or self.active_snapshot())/"manifest.json").read_text(encoding="utf-8"))
  except (OSError,TypeError,json.JSONDecodeError):return {}
 def core_paths(self):
  snap=self.active_snapshot();return {n:snap/"raw"/n for n in CORE_FILES} if snap else {}
 def source_hashes(self):return {x["filename"]:x["sha256"] for x in self.manifest().get("files",[])}
 @staticmethod
 def _atomic_json(path,payload):
  path.parent.mkdir(parents=True,exist_ok=True);part=path.with_name(path.name+".part");part.write_text(json.dumps(payload,indent=2),encoding="utf-8");os.replace(part,path)
 def _write_manifest(self,snap,payload):self._atomic_json(snap/"manifest.json",payload)
