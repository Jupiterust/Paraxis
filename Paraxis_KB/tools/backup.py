from __future__ import annotations

import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from verify import verify
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[2]
KB = PROJECT / "Paraxis_KB"
TARGET_ROOT = Path(r"\\?\D:\Paraxis_Backups")


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest().upper()


def copy_one(source: Path, destination: Path):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not source.resolve().is_relative_to(PROJECT) or destination.exists():
        raise RuntimeError(str(source))
    shutil.copy2(source,destination)
    source_hash = digest(source)
    target_hash = digest(destination)
    if source_hash != target_hash or source.stat().st_size != destination.stat().st_size:
        raise IOError(str(source))
    return {
        "source_relative_path": source.relative_to(PROJECT).as_posix(),
        "destination_relative_path": destination.relative_to(BACKUP).as_posix(),
        "bytes": source.stat().st_size,
        "source_sha256": source_hash,
        "destination_sha256": target_hash,
    }


def copy_tree(source_root: Path, destination_root: Path, exclude_dirs: set[str]):
    def collect():
        for current, dirs, files in os.walk(source_root,onerror=raise_error):
            dirs[:] = sorted(d for d in dirs if d not in exclude_dirs)
            for name in sorted(files):
                yield Path(current)/name
    with ThreadPoolExecutor(6) as pool:
        return list(pool.map(lambda path:copy_one(path,destination_root/path.relative_to(PROJECT)),collect()))


def raise_error(exc):
    raise exc


def load_task_package():
    candidates = sorted((KB / "handoff" / "tasks").glob("F1-static_*/manifest.json"))
    if not candidates:
        raise RuntimeError("F1-static task package is missing")
    manifest_path = candidates[-1]
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    package_root = manifest_path.parent
    if not verify(package_root)["passed"]:
        raise ValueError("incomplete portable package")
    return manifest, package_root


def copy_key_research(destination_root: Path):
    manifest, package_root = load_task_package()
    for r in manifest["files"]:
        rel = r["source_relative_path"]
        if not rel.startswith("Paraxis_KB/") and digest(PROJECT/rel) != r["source_sha256"]:
            raise RuntimeError("re-export changed task: "+rel)
    paths = set()
    for record in manifest["files"]:
        paths.add(record["source_relative_path"])
    evidence = KB / "index" / "evidence.jsonl"
    for line in evidence.read_text(encoding="utf-8").splitlines():
        if line.strip():
            record = json.loads(line)
            if record.get("available") and record.get("relative_path"):
                paths.add(record["relative_path"])
    authorizations = KB / "index" / "authorizations.jsonl"
    for line in authorizations.read_text(encoding="utf-8").splitlines():
        if line.strip():
            record = json.loads(line)
            if record.get("relative_path") and not record["relative_path"].startswith("Paraxis_KB/"):
                paths.add(record["relative_path"])
    expanded = set()
    for name in paths:
        path = PROJECT/name
        path.resolve().relative_to(PROJECT)
        if path.is_dir():
            expanded.update(q.relative_to(PROJECT).as_posix() for q in path.rglob("*") if q.is_file())
        else:
            expanded.add(name)
    paths = expanded
    records = []
    missing = []
    for relative in sorted(paths):
        source = PROJECT / relative
        if not source.exists():
            missing.append(relative)
            continue
        destination = destination_root / "sources" / relative
        records.append(copy_one(source, destination))
    package_manifest = {
        "layer": "B-key-research",
        "created": now(),
        "task_package": str(package_root),
        "included_count": len(records),
        "missing_count": len(missing),
        "missing": missing,
        "files": records,
    }
    (destination_root / "backup_manifest.json").write_text(json.dumps(package_manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return package_manifest


def restore_test(backup_root: Path, a_manifest: dict, b_manifest: dict):
    restore_root = backup_root / "restore_test" / "Paraxis"
    if restore_root.exists():
        raise RuntimeError(f"restore test target already exists: {restore_root}")
    restore_root.mkdir(parents=True)
    checked = {}
    def restore_record(r):
        source = backup_root/r["destination_relative_path"]
        dest = restore_root/r["source_relative_path"]
        dest.parent.mkdir(parents=True,exist_ok=True)
        if not dest.exists():
            shutil.copy2(source,dest)
        if dest.stat().st_size != r["bytes"] or digest(dest) != r["source_sha256"]:
            raise IOError(str(dest))
    for layer in (a_manifest,b_manifest):
        with ThreadPoolExecutor(6) as pool:
            list(pool.map(restore_record,layer["files"]))
        checked[layer["layer"]] = len(layer["files"])
    kb_tool = restore_root / "Paraxis_KB" / "tools" / "kb.py"
    commands = []
    for command in [[sys.executable, "-X", "utf8", str(kb_tool), "check"], [sys.executable, "-X", "utf8", str(kb_tool), "selftest"], [sys.executable, "-X", "utf8", str(kb_tool), "coldstart"]]:
        result = subprocess.run(command, cwd=str(restore_root), capture_output=True, text=True, encoding="utf-8")
        commands.append({"command": command, "returncode": result.returncode, "stdout": result.stdout, "stderr": result.stderr})
    passed = all(item["returncode"] == 0 for item in commands)
    output = {"verified_before_commands":checked, "restore_root": str(restore_root), "commands": commands, "passed": passed}
    (backup_root / "restore_test" / "restore_test.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return output


def main():
    global BACKUP
    stamp = datetime.now().astimezone().strftime("%Y%m%dT%H%M%S%z")
    BACKUP = TARGET_ROOT / (stamp + "_" + str(os.getpid()))
    if BACKUP.exists():
        raise SystemExit(f"backup target already exists: {BACKUP}")
    if PROJECT != Path(r"E:\Paraxis"):
        raise RuntimeError("only run backups from the live KB")
    BACKUP.mkdir(parents=True)
    (BACKUP/"started.json").write_text(json.dumps(dict(time=now(),source=str(PROJECT))),"utf8")
    print(str(BACKUP),flush=True)
    (BACKUP / "A_KB").mkdir()
    (BACKUP / "B_key_research").mkdir()
    (BACKUP / "C_full_engineering").mkdir()

    a_records = copy_tree(KB,BACKUP/"A_KB",set())
    a_manifest = {"layer": "A-KB", "created": now(), "included_count": len(a_records), "files": a_records}
    (BACKUP / "A_KB" / "backup_manifest.json").write_text(json.dumps(a_manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    b_manifest = copy_key_research(BACKUP / "B_key_research")
    if b_manifest["missing"]:
        raise RuntimeError(b_manifest["missing"])
    restore = restore_test(BACKUP,a_manifest,b_manifest)
    print("restore",restore["passed"],flush=True)
    c_records = copy_tree(PROJECT, BACKUP / "C_full_engineering", {"Paraxis_KB", ".git", "__pycache__"})
    c_manifest = {"layer": "C-full-engineering", "created": now(), "excluded": ["Paraxis_KB", ".git", "__pycache__"], "included_count": len(c_records), "files": c_records}
    (BACKUP / "C_full_engineering" / "backup_manifest.json").write_text(json.dumps(c_manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


    c_ids = {r["source_relative_path"]:r["source_sha256"] for r in c_records}
    for record in b_manifest["files"]:
        key = record["source_relative_path"]
        if not key.startswith("Paraxis_KB/") and c_ids.get(key) != record["source_sha256"]:
            raise RuntimeError("B/C mismatch: "+key)
    summary = {
        "backup_version": "1.1",
        "created": now(),
        "source_root": str(PROJECT),
        "target_root": str(BACKUP),
        "target_drive": "D:",
        "disk_mapping": disks,
        "layers": {"A_KB": a_manifest["included_count"], "B_key_research": b_manifest["included_count"], "C_full_engineering": c_manifest["included_count"]},
        "manifests": {name:digest(BACKUP/name/"backup_manifest.json") for name in ("A_KB","B_key_research","C_full_engineering")},
        "missing_key_research": b_manifest["missing"],
        "restore_test": restore,
        "passed": restore["passed"],
        "cloud_upload": False,
    }
    (BACKUP / "backup_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(summary["layers"],summary["passed"])
    if not summary["passed"]:
        raise RuntimeError("restore check failed")


if __name__ == "__main__":
    disks = json.loads(subprocess.check_output(["powershell","-NoProfile","-Command",
        "Get-Partition -DriveLetter D,E | Select-Object DiskNumber,DriveLetter | ConvertTo-Json"],text=True))
    if len({row["DiskNumber"] for row in disks}) != 2:
        raise SystemExit("disk independence not confirmed")
    BACKUP = None
    try:
        main()
    except BaseException as exc:
        if BACKUP and (BACKUP/"started.json").exists() and not (BACKUP/"backup_summary.json").exists():
            with (BACKUP/"failed.json").open("x",encoding="utf8") as out:
                json.dump(dict(time=now(),error=repr(exc)),out,ensure_ascii=False)
        raise
