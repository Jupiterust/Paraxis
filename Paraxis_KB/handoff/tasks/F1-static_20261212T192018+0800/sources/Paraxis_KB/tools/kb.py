from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import tempfile
import uuid
from datetime import datetime
from pathlib import Path

KB = Path(__file__).resolve().parents[1]
ROOT = KB.parent
EXCLUDED = {"Paraxis_KB", ".git", "__pycache__"}
INVENTORY = KB / "index" / "files.csv"
EVIDENCE = KB / "index" / "evidence.jsonl"
AUTHOR = KB / "index" / "authorizations.jsonl"
EVENTS = KB / "index" / "events.jsonl"
SCAN_HISTORY = KB / "index" / "scan_history.jsonl"
KB_VERSION = "1.1"


def now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def atomic_write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".writing")
    temporary.write_bytes(data)
    os.replace(temporary, path)


def append_jsonl(path: Path, record: dict, identity_field: str | None = None):
    """Append a record without silently duplicating an existing identity."""
    records = read_jsonl(path)
    if identity_field and any(item.get(identity_field) == record.get(identity_field) for item in records):
        return {"status": "duplicate", "record": record}
    payload = "".join(json.dumps(item, ensure_ascii=False, separators=(",", ":")) + "\n" for item in records + [record])
    atomic_write(path, payload.encode("utf-8"))
    return {"status": "appended", "record": record}


def publish_if_unchanged(path: Path, data: bytes, expected_sha256: str):
    """Publish atomically only when the caller's base snapshot is current."""
    actual = sha256(path) if path.exists() else None
    if actual != expected_sha256.upper():
        raise RuntimeError(f"stale snapshot for {path}: expected {expected_sha256}, got {actual}")
    atomic_write(path, data)


def same_name_different_hashes(root: Path):
    groups = {}
    for path in root.rglob("*"):
        if path.is_file():
            groups.setdefault(path.name, []).append(path)
    collisions = []
    for name, paths in groups.items():
        hashes = {sha256(path) for path in paths}
        if len(paths) > 1 and len(hashes) > 1:
            collisions.append({"name": name, "paths": [str(path) for path in paths], "sha256": sorted(hashes)})
    return collisions


def relative(path: Path) -> str:
    return path.resolve().relative_to(ROOT.resolve()).as_posix()


def iter_files():
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        rel = path.relative_to(ROOT)
        if any(part in EXCLUDED for part in rel.parts):
            continue
        if path.name.endswith(".writing"):
            continue
        yield path


def scan():
    previous_scan = None
    previous_rows = {}
    scan_path = KB / "index" / "scan.json"
    if scan_path.exists():
        try:
            previous_scan = json.loads(scan_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            previous_scan = None
    if INVENTORY.exists():
        try:
            with INVENTORY.open("r", encoding="utf-8", newline="") as stream:
                for row in csv.DictReader(stream):
                    previous_rows[row["relative_path"]] = row
        except (OSError, csv.Error, KeyError):
            previous_rows = {}
    rows = []
    for path in iter_files():
        stat = path.stat()
        rows.append({
            "relative_path": relative(path),
            "name": path.name,
            "extension": path.suffix.lower(),
            "bytes": stat.st_size,
            "mtime_local": datetime.fromtimestamp(stat.st_mtime).astimezone().isoformat(timespec="seconds"),
            "hash_status": "metadata_only",
        })
    rows.sort(key=lambda row: row["relative_path"].casefold())
    fields = ["relative_path", "name", "extension", "bytes", "mtime_local", "hash_status"]
    output = [",".join(fields)]
    for row in rows:
        output.append(",".join('"' + str(row[field]).replace('"', '""') + '"' for field in fields))
    atomic_write(INVENTORY, ("\n".join(output) + "\n").encode("utf-8"))
    current_rows = {row["relative_path"]: row for row in rows}
    added = sorted(set(current_rows) - set(previous_rows))
    removed = sorted(set(previous_rows) - set(current_rows))
    metadata_changed = sorted(
        path for path in set(current_rows) & set(previous_rows)
        if current_rows[path]["bytes"] != previous_rows[path].get("bytes")
        or current_rows[path]["mtime_local"] != previous_rows[path].get("mtime_local")
    )
    scan_id = f"scan:{datetime.now().astimezone().strftime('%Y%m%dT%H%M%S%z')}:{uuid.uuid4().hex[:8]}"
    record = {
        "scan_id": scan_id,
        "scan_time": now(),
        "root": str(ROOT),
        "files": len(rows),
        "bytes": sum(row["bytes"] for row in rows),
        "excluded_directory_names": sorted(EXCLUDED),
        "hash_policy": "project-wide metadata, direct SHA-256 for selected evidence only",
        "previous_scan_id": previous_scan.get("scan_id") if previous_scan else None,
        "diff": {
            "added_metadata_paths": len(added),
            "removed_metadata_paths": len(removed),
            "metadata_changed_paths": len(metadata_changed),
            "moved_paths": "unknown_without_content_hashes",
            "content_changed_paths": "unknown_without_content_hashes",
            "added_examples": added[:20],
            "removed_examples": removed[:20],
            "metadata_changed_examples": metadata_changed[:20],
        },
    }
    atomic_write(scan_path, (json.dumps(record, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    append_jsonl(SCAN_HISTORY, record, identity_field="scan_id")
    print(json.dumps(record, ensure_ascii=False, indent=2))


def read_jsonl(path: Path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def check():
    failures = []
    checked = 0
    for source in (EVIDENCE, AUTHOR):
        for record in read_jsonl(source):
            rel = record.get("relative_path")
            if not rel:
                continue
            path = ROOT / Path(rel)
            if not path.exists():
                failures.append({"file": rel, "reason": "missing"})
                continue
            checked += 1
            expected = record.get("sha256")
            if expected and sha256(path) != expected.upper():
                failures.append({"file": rel, "reason": "sha256_mismatch"})
            if record.get("bytes") is not None and path.stat().st_size != record["bytes"]:
                failures.append({"file": rel, "reason": "byte_mismatch"})
    result = {"checked": checked, "failures": failures, "passed": not failures, "time": now()}
    atomic_write(KB / "index" / "last_check.json", (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


def selftest():
    with tempfile.TemporaryDirectory(prefix="paraxis_kb_test_") as temporary:
        base = Path(temporary)
        tests = []

        def add(test_id, expected, actual, inputs, function, log=""):
            passed = expected == actual
            tests.append({
                "test_id": test_id,
                "input_condition": inputs,
                "function": function,
                "actual_result": actual,
                "expected_result": expected,
                "status": "PASS" if passed else "FAIL",
                "log": log,
            })

        current = base / "state.json"
        current.write_text('{"version":2,"status":"new"}\n', encoding="utf-8")
        base_hash = sha256(current)
        stale_rejected = False
        try:
            publish_if_unchanged(current, b'{"version":1}\n', "0" * 64)
        except RuntimeError:
            stale_rejected = True
        add("A-old-snapshot-protection", True, stale_rejected, "current state version 2, stale expected hash", "publish_if_unchanged")

        role_log = base / "roles.jsonl"
        original = {"event_id": "role-1", "role": "analysis-agent-1", "status": "original"}
        correction = {"event_id": "role-correction-1", "role": "analysis-agent-2", "corrects": "role-1", "status": "correction"}
        append_jsonl(role_log, original, "event_id")
        append_jsonl(role_log, correction, "event_id")
        role_records = read_jsonl(role_log)
        add("B-role-correction-history", True, len(role_records) == 2 and role_records[0] == original and role_records[1]["corrects"] == "role-1", "original role plus correction event", "append_jsonl")

        missing = base / "references.jsonl"
        missing.write_text(json.dumps({"relative_path": "missing/source.json"}) + "\n", encoding="utf-8")
        missing_records = read_jsonl(missing)
        missing_result = [record["relative_path"] for record in missing_records if not (base / record["relative_path"]).exists()]
        add("C-missing-dependency", ["missing/source.json"], missing_result, "one reference to absent source", "read_jsonl plus existence check")

        first = base / "originals" / "receipt.json"
        first.parent.mkdir()
        first.write_text('{"call_id":"x","count":1}\n', encoding="utf-8")
        moved = base / "moved" / "receipt.json"
        moved.parent.mkdir()
        shutil.copy2(first, moved)
        different = base / "other" / "receipt.json"
        different.parent.mkdir()
        different.write_text('{"call_id":"x","count":2}\n', encoding="utf-8")
        collisions = same_name_different_hashes(base)
        add("D-same-name-different-hash", True, bool(collisions and collisions[0]["name"] == "receipt.json" and len(collisions[0]["sha256"]) == 2), "three receipt.json files, two contents", "same_name_different_hashes")

        final = base / "atomic.json"
        atomic_write(final, b'{"complete":true}\n')
        interrupted = final.with_name(final.name + ".writing")
        interrupted.write_bytes(b'{"complete":')
        add("E-atomic-write-interruption", True, final.read_bytes() == b'{"complete":true}\n' and interrupted.exists(), "old final file plus incomplete .writing file", "atomic_write")

        events = base / "events.jsonl"
        receipt = {"event_id": "call-1", "call_id": "same", "count": 1}
        first_append = append_jsonl(events, receipt, "event_id")
        second_append = append_jsonl(events, receipt, "event_id")
        distinct = append_jsonl(events, {"event_id": "call-2", "call_id": "same", "count": 1}, "event_id")
        event_records = read_jsonl(events)
        add("F-duplicate-receipt", True, second_append["status"] == "duplicate" and distinct["status"] == "appended" and len(event_records) == 2, "same event ID repeated, distinct event ID retained", "append_jsonl identity deduplication")

        result = {
            "version": KB_VERSION,
            "tests": tests,
            "passed": all(test["status"] == "PASS" for test in tests),
        }
    output = KB / "tests" / "synthetic_checks.json"
    atomic_write(output, (json.dumps({"time": now(), **result}, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    atomic_write(KB / "tests" / "behavior_tests.json", (json.dumps({"time": now(), **result}, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))


def coldstart():
    required = [KB / "START_HERE.md", KB / "CURRENT_STATE.md", KB / "BASELINE.md", KB / "WORKFLOW.md"]
    texts = {path.name: path.read_text(encoding="utf-8") for path in required}
    evidence = read_jsonl(EVIDENCE)
    evidence_paths = [ROOT / Path(record["relative_path"]) for record in evidence if record.get("available")]
    checks = {
        "core_entries_read": all(path.exists() for path in required),
        "current_model_located": "O7P7–N16" in texts["CURRENT_STATE.md"] or "O7P7-N16" in texts["CURRENT_STATE.md"],
        "current_stop_located": "D-P" in texts["CURRENT_STATE.md"] and "凸组合" in texts["CURRENT_STATE.md"],
        "budget_located": "12,530／24,000" in texts["CURRENT_STATE.md"],
        "authorization_boundary_located": "JP" in texts["WORKFLOW.md"] and "授权" in texts["START_HERE.md"],
        "evidence_paths_resolve": all(path.exists() for path in evidence_paths),
        "d_p_source_present": any("D-P同键零LP静力回验/D-P_完整正载验收.json" in path.as_posix() for path in evidence_paths),
        "convex_source_present": any("完整凸组合验收/完整同姿零载正载凸组合验收.json" in path.as_posix() for path in evidence_paths),
    }
    result = {
        "time": now(),
        "mode": "self_check_only",
        "external_fresh_agent": False,
        "cold_start_external_acceptance": "pending",
        "checks": checks,
        "passed": all(checks.values()),
        "note": "This run used only the KB entries and indexed source paths. It is an executable cold-start self-check, not an independent new-agent interview.",
    }
    atomic_write(KB / "tests" / "cold_start_self_check.json", (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))


def handoff():
    core = ["START_HERE.md", "BASELINE.md", "CURRENT_STATE.md", "WORKFLOW.md", "index/SCHEMA.md", "index/evidence.jsonl", "index/study_index.jsonl", "index/events.jsonl", "index/authorizations.jsonl", "index/scan.json", "index/scan_history.jsonl", "index/last_check.json", "tests/synthetic_checks.json", "tests/behavior_tests.json", "tests/cold_start_self_check.json"]
    included = []
    for rel in core:
        path = KB / rel
        included.append({"path": "Paraxis_KB/" + rel, "exists": path.exists(), "bytes": path.stat().st_size if path.exists() else None})
    package = {
        "created": now(),
        "root_mapping": {"package_root": "Paraxis_KB", "project_root": str(ROOT)},
        "read_first": ["Paraxis_KB/START_HERE.md", "Paraxis_KB/CURRENT_STATE.md", "Paraxis_KB/BASELINE.md", "Paraxis_KB/WORKFLOW.md"],
        "included": included,
        "excluded": ["full matrices and vectors unless explicitly listed in evidence records", "CAD native sources", "complete historical archive"],
        "evidence_rule": "Pointers do not replace source files. Missing or unhashable originals remain evidence gaps.",
    }
    atomic_write(KB / "handoff" / "current_minimal_package.json", (json.dumps(package, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(package, ensure_ascii=False, indent=2))


F1_TASK_PATHS = [
    "Paraxis_KB/START_HERE.md",
    "Paraxis_KB/BASELINE.md",
    "Paraxis_KB/CURRENT_STATE.md",
    "Paraxis_KB/WORKFLOW.md",
    "Paraxis_KB/index/SCHEMA.md",
    "Paraxis_KB/index/evidence.jsonl",
    "Paraxis_KB/index/authorizations.jsonl",
    "Paraxis_KB/index/events.jsonl",
    "Paraxis_KB/tools/kb.py",
    "Paraxis_KB/tests/behavior_tests.json",
    "Paraxis_KB/tests/cold_start_self_check.json",
    "Paraxis_KB/tests/synthetic_checks.json",
    "Paraxis_可持续知识管理与Agent接续机制_分析Agent1执行提示词_v1.0.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_任务书待联合审核/Paraxis_O7P7-N16_W0主动轴角窗敏感性_右足纵向落点可行域与准静态接载联合研究_A-D正式执行任务书_v1.0_待三方签批.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组_F1双足定姿准静态接载_四槽JP原始执行授权登记.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/D包独立几何/D-F1原预留槽/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-Z固定三列同键算术补正/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-Z固定三列同键算术补正/C-Z固定三列_完整格力与承力验收.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-Z固定三列同键算术补正/C-Z固定三列_补正向量与误差分项.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-Z_LP矩阵与格序.npz",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-Z同键零LP静力回验/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-Z同键零LP静力回验/D-Z静力回验_完整约束及承力验收.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-Z同键零LP静力回验/D-Z静力回验_补正向量与误差.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-Z原预留槽独立零载/D-Z_LP矩阵与格序.npz",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-P固定比例0p4单次定姿回验/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-P固定比例0p4单次定姿回验/C-P定姿回验_完整约束及接口.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-P固定比例0p4单次定姿回验/C-P定姿回验_唯一格力与误差.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/C-P原预留槽正载查询/C-P_原矩阵与格序.npz",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P原预留槽独立正载/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P原预留槽独立正载/D-P_调用账.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P原预留槽独立正载/D-P_原生控制台.txt",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P原预留槽独立正载/D-P_求解原量.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P原预留槽独立正载/D-P_原矩阵与格序.npz",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P同键零LP静力回验/联合审核报告.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P同键零LP静力回验/D-P_完整正载验收.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P同键零LP静力回验/D-P_补正向量与误差.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P同键零LP静力回验/D-P同键回验_调用账.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/D-P同键零LP静力回验/JP本轮授权摘录.md",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/完整凸组合验收/convex_acceptance.py",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/完整凸组合验收/完整同姿零载正载凸组合验收.json",
    "first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_O7P7-N16_W0主动轴角窗敏感性_A-D执行/51组F1同姿静力接载/完整凸组合验收/联合审核报告.md",
]


def handoff_task(task: str):
    if task != "F1-static":
        raise ValueError(f"unsupported task: {task}")
    stamp = datetime.now().astimezone().strftime("%Y%m%dT%H%M%S%z")
    output = KB / "handoff" / "tasks" / f"{task}_{stamp}"
    suffix = 1
    while output.exists():
        output = KB / "handoff" / "tasks" / f"{task}_{stamp}_{suffix}"
        suffix += 1
    output.mkdir(parents=True)
    manifest = []
    missing = []
    for rel in F1_TASK_PATHS:
        source = ROOT / Path(rel)
        if not source.exists():
            missing.append(rel)
            continue
        destination = output / "sources" / Path(rel)
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        manifest.append({
            "source_relative_path": rel,
            "package_relative_path": destination.relative_to(output).as_posix(),
            "bytes": source.stat().st_size,
            "source_sha256": sha256(source),
            "package_sha256": sha256(destination),
        })
    package = {
        "package_version": "1.1",
        "task": task,
        "created": now(),
        "source_root": str(ROOT),
        "package_root": str(output),
        "included_count": len(manifest),
        "missing_count": len(missing),
        "missing_dependencies": missing,
        "files": manifest,
        "evidence_rule": "package pointers and copies retain source-relative paths; missing dependencies remain explicit",
    }
    atomic_write(output / "manifest.json", (json.dumps(package, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    readme = [
        f"# Paraxis task handoff {task}",
        "",
        "This package is a read-only task handoff. It contains copied evidence and a source-relative manifest.",
        f"Created {package['created']}",
        f"Included files {len(manifest)}",
        f"Missing dependencies {len(missing)}",
        "",
        "Read `manifest.json` first. A missing dependency prevents claims that the task evidence is complete.",
    ]
    atomic_write(output / "README.md", ("\n".join(readme) + "\n").encode("utf-8"))
    print(json.dumps({"task": task, "package": str(output), "included": len(manifest), "missing": missing}, ensure_ascii=False, indent=2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["scan", "check", "selftest", "coldstart", "handoff", "handoff-task"])
    parser.add_argument("--task", default=None, help="task name for handoff-task, currently F1-static")
    command = parser.parse_args().command
    if command == "scan":
        scan()
    elif command == "check":
        raise SystemExit(check())
    elif command == "selftest":
        selftest()
    elif command == "coldstart":
        coldstart()
    elif command == "handoff-task":
        if not parser.parse_args().task:
            raise SystemExit("handoff-task requires --task F1-static")
        handoff_task(parser.parse_args().task)
    else:
        handoff()


if __name__ == "__main__":
    main()
