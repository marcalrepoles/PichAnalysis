import zipfile
import pytest
from pichanalysis.core.project import ProjectError,create_project,open_project
from pichanalysis.core.project_management import audit_project,copy_project,create_backup,move_project,restore_backup,validate_backup

def test_backup_restore_preserves_history_identity_and_relative_paths(tmp_path):
    project=create_project(tmp_path/"projects","Original");result=project.root/"analyses/run/result.csv";result.parent.mkdir(parents=True);result.write_text("protein,value\nP1,2\n")
    script=project.root/"scripts/runs/R1/effective.R";script.parent.mkdir(parents=True);script.write_text("# executed\n")
    project.config["input"]["processed_file"]="input/processed/data.csv";(project.root/"input/processed/data.csv").write_text("id\nP1\n");project.save();identity=project.config["experiment"]["id"]
    backup=create_backup(project,tmp_path/"portable.pichbackup");manifest=validate_backup(backup)
    assert manifest["project_id"]==identity and "shared databases" in manifest["excluded"]
    restored=restore_backup(backup,tmp_path/"restored")
    assert restored.config["experiment"]["id"]==identity and restored.config["input"]["processed_file"]=="input/processed/data.csv"
    assert (restored.root/"analyses/run/result.csv").read_text()==result.read_text() and (restored.root/"scripts/runs/R1/effective.R").is_file()
    assert audit_project(restored)==[]
    with pytest.raises(ProjectError,match="already exists"):restore_backup(backup,tmp_path/"restored")

def test_corrupt_backup_never_replaces_valid_project_and_copy_move_are_safe(tmp_path):
    project=create_project(tmp_path/"projects","Source");backup=create_backup(project,tmp_path/"good.pichbackup")
    corrupt=tmp_path/"corrupt.pichbackup";corrupt.write_bytes(backup.read_bytes())
    with zipfile.ZipFile(corrupt,"a") as archive:archive.writestr("project.json",b"tampered")
    with pytest.raises(ProjectError,match="integrity"):restore_backup(corrupt,tmp_path/"restore")
    assert not (tmp_path/"restore/Source").exists() and open_project(project.root).name=="Source"
    copied=copy_project(project,tmp_path/"copies","Copy");assert copied.name=="Copy" and project.root.is_dir()
    moved=move_project(copied,tmp_path/"moved","Moved");assert moved.name=="Moved" and not copied.root.exists()
    with pytest.raises(ProjectError,match="already exists"):copy_project(project,tmp_path/"moved","Moved")

def test_audit_reports_missing_and_external_references_without_mutation(tmp_path):
    project=create_project(tmp_path,"Audit");project.config["input"]["original_file"]="input/original/missing.csv";project.config["input"]["processed_file"]=str(tmp_path/"external.csv");project.save()
    issues=audit_project(project);assert {item["kind"] for item in issues}=={"missing_file","external_reference"}
    assert project.config["input"]["original_file"]=="input/original/missing.csv"
