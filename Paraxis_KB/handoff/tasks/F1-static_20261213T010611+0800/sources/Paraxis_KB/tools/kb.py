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


def atomic_write(path: Path, data: bytes, expected=None, interrupt=False):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_name(path.name + ".writing")
    with tmp.open("xb") as out:
        if expected is not None and (sha256(path) if path.exists() else "NEW") != expected:
            out.close()
            tmp.unlink()
            raise RuntimeError(f"stale snapshot: {path}")
        if interrupt:
            out.write(data[:len(data)//2])
            raise InterruptedError("synthetic interruption")
        out.write(data)
        out.flush()
        os.fsync(out.fileno())
    os.replace(tmp,path)


def append_jsonl(path,record,identity_field=None):
    exists = path.exists()
    raw = path.read_bytes() if exists else b""
    for line in raw.splitlines():
        if not line.strip():
            continue
        old = json.loads(line)
        if identity_field and old.get(identity_field) == record[identity_field]:
            if old != record:
                raise ValueError("conflicting identity")
            return {"status":"duplicate","record":record}
    payload = raw + (b"\n" if raw and not raw.endswith(b"\n") else b"")
    payload += (json.dumps(record,ensure_ascii=False)+"\n").encode("utf8")
    atomic_write(path,payload,hashlib.sha256(raw).hexdigest().upper() if exists else "NEW")
    return {"status":"appended","record":record}


def publish_if_unchanged(path,data,expected_sha256):
    atomic_write(path,data,expected_sha256.upper())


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
    def fail(error):
        raise error
    for parent,dirs,names in os.walk(ROOT,onerror=fail):
        dirs[:] = [d for d in dirs if d not in EXCLUDED]
        for name in names:
            if not name.endswith(".writing"):
                yield Path(parent)/name


def scan():
    previous_scan = None
    previous_rows = {}
    scan_path = KB / "index" / "scan.json"
    if scan_path.exists():
        try:
            previous_scan = json.loads(scan_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            previous_scan = None
    if previous_scan and previous_scan.get("inventory_sha256") and (
        not INVENTORY.exists() or sha256(INVENTORY) != previous_scan["inventory_sha256"]):
        raise RuntimeError("inventory and previous scan differ, inspect interrupted scan")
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
    inventory_data = ("\n".join(output) + "\n").encode("utf-8")
    current_rows = {row["relative_path"]: row for row in rows}
    added = sorted(set(current_rows) - set(previous_rows))
    removed = sorted(set(previous_rows) - set(current_rows))
    metadata_changed = sorted(
        path for path in set(current_rows) & set(previous_rows)
        if str(current_rows[path]["bytes"]) != previous_rows[path].get("bytes")
        or current_rows[path]["mtime_local"] != previous_rows[path].get("mtime_local")
    )
    scan_id = f"scan:{datetime.now().astimezone().strftime('%Y%m%dT%H%M%S%z')}:{uuid.uuid4().hex[:8]}"
    record = {
        "scan_id": scan_id,
        "scan_time": now(),
        "root": str(ROOT),
        "files": len(rows),
        "inventory_sha256": hashlib.sha256(inventory_data).hexdigest().upper(),
        "scope": "recursive metadata excluding *.writing and listed directory names",
        "file_delta": len(rows) - previous_scan["files"] if previous_scan else None,
        "byte_delta": sum(row["bytes"] for row in rows) - previous_scan["bytes"] if previous_scan else None,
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
    # Keep the prior matched pair to recover from a stop between the two replacements.
    if previous_scan and INVENTORY.is_file():
        import zipfile
        archive = KB/"snapshots"/(scan_id.split(":")[-1]+"_previous.zip")
        archive.parent.mkdir(exist_ok=True)
        with zipfile.ZipFile(archive,"x",compression=zipfile.ZIP_DEFLATED) as bundle:
            for src in [INVENTORY,scan_path,SCAN_HISTORY]:
                if src.exists():
                    bundle.write(src,src.name)
    atomic_write(INVENTORY,inventory_data)
    atomic_write(scan_path, (json.dumps(record, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    append_jsonl(SCAN_HISTORY, record, identity_field="scan_id")
    print(json.dumps(record, ensure_ascii=False, indent=2))


def read_jsonl(path: Path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def inspect_refs(root,sources):
    failures,checked,hashed = [],0,0
    for source in sources:
        rows = read_jsonl(source)
        if not rows:
            failures.append(dict(file=str(source),reason="missing_or_empty_index",affected=source.name))
        for r in rows:
            rel = r.get("relative_path")
            if not rel and r.get("source_note"):
                continue
            path = root / (rel or "")
            item = dict(file=rel,affected=r.get("id"))
            if not rel or not path.resolve().is_relative_to(root.resolve()) or not path.exists():
                failures.append(dict(item,reason="missing"))
                continue
            checked += 1
            if r.get("sha256"):
                hashed += 1
                if not path.is_file() or sha256(path) != r["sha256"].upper():
                    failures.append(dict(item,reason="sha256_mismatch"))
            if r.get("bytes") is not None and path.stat().st_size != r["bytes"]:
                failures.append(dict(item,reason="byte_mismatch"))
    return dict(checked=checked,hashed=hashed,failures=failures,passed=not failures,time=now())


def pending(root):
    return sorted(p.relative_to(root).as_posix() for p in root.rglob("*.writing")
                  if "sources" not in p.relative_to(root).parts)


def check():
    result = inspect_refs(ROOT,[EVIDENCE,AUTHOR])
    if result["passed"]:
        try:
            _, sources = task_sources()
            for name,(size,identity) in sources.items():
                p = ROOT/name
                if not p.is_file() or p.stat().st_size != size or sha256(p)!=identity:
                    result["failures"].append(dict(file=name,affected="F1-static",reason="missing_or_changed"))
            result["task_expected"] = len(sources)
            result["passed"] = not result["failures"]
        except (KeyError,OSError,ValueError) as exc:
            result["failures"].append(dict(affected="F1-static",reason=str(exc)))
            result["passed"] = False
    result["pending"] = pending(KB)
    result["passed"] = result["passed"] and not result["pending"]
    atomic_write(KB / "index" / "last_check.json", (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


def effective_roles(records):
    roles = {}
    for row in records:
        session = row.get("corrects",row["event_id"])
        if "corrects" in row and session not in roles:
            raise ValueError(session)
        roles[session] = row["role"]
    return roles


def receipt_total(records):
    counts = {}
    for r in records:
        if counts.setdefault(r["call_id"],r["count"]) != r["count"]:
            raise ValueError(r["call_id"])
    return sum(counts.values())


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
                "log": log or f"{function} returned {actual!r}",
            })

        current = base / "state.json"
        old, new = b'{"v":1}', b'{"v":2}'
        atomic_write(current,old)
        base_hash = sha256(current)
        publish_if_unchanged(current,new,base_hash)
        rejected = False
        try:
            publish_if_unchanged(current,old,base_hash)
        except RuntimeError:
            rejected = True
        add("A",[True,2],[rejected,json.loads(current.read_bytes())["v"]],
            "v1 -> v2 -> replay v1 with stale base","publish_if_unchanged")

        role_log = base / "roles.jsonl"
        original = {"event_id": "role-1", "role": "analysis-agent-1", "status": "original"}
        correction = {"event_id": "role-correction-1", "role": "analysis-agent-2", "corrects": "role-1", "status": "correction"}
        append_jsonl(role_log, original, "event_id")
        append_jsonl(role_log, correction, "event_id")
        role_records = read_jsonl(role_log)
        add("B",[original,{"role-1":"analysis-agent-2"},1],
            [role_records[0],effective_roles(role_records),len(effective_roles(role_records))],
            "one session, two signatures","append_jsonl/effective_roles")

        missing = base / "references.jsonl"
        append_jsonl(missing,dict(id="E1",relative_path="missing/source.json"))
        add("C",[dict(file="missing/source.json",affected="E1",reason="missing")],
            inspect_refs(base,[missing])["failures"],"missing E1","inspect_refs")

        first = base / "originals" / "receipt.json"
        first.parent.mkdir()
        first.write_text('{"call_id":"x","count":1}\n', encoding="utf-8")
        moved = base / "moved" / "receipt.json"
        moved.parent.mkdir()
        shutil.copy2(first, moved)
        different = base / "other" / "receipt.json"
        different.parent.mkdir()
        different.write_text('{"call_id":"x","count":22}\n', encoding="utf-8")
        collisions = same_name_different_hashes(base)
        add("D",["receipt.json",2,True,True],[collisions[0]["name"],
            len(collisions[0]["sha256"]),first.stat().st_size != different.stat().st_size,
            sha256(first)==sha256(moved)],"same name, copy, different bytes","same_name_different_hashes")

        final = base / "atomic.json"
        atomic_write(final,old)
        try:
            atomic_write(final,new,interrupt=True)
        except InterruptedError:
            pass
        add("E",[old.decode(),["atomic.json.writing"],len(new)//2],
            [final.read_text(),pending(base),(base/"atomic.json.writing").stat().st_size],
            "interrupt after half write","atomic_write/pending")

        events = base / "events.jsonl"
        receipt = dict(event_id="e1",call_id="c1",count=1)
        totals = []
        for r in [receipt,receipt,dict(receipt,event_id="e2"),dict(receipt,event_id="e3",call_id="c2")]:
            status = append_jsonl(events,r,"event_id")["status"]
            totals.append([status,receipt_total(read_jsonl(events))])
        add("F",[["appended",1],["duplicate",1],["appended",1],["appended",2]],totals,
            "duplicate event, overlapping receipts, distinct call","append_jsonl/receipt_total")

        result = {
            "version": KB_VERSION,
            "tests": tests,
            "passed": all(test["status"] == "PASS" for test in tests),
        }
    output = KB / "tests" / "synthetic_checks.json"
    atomic_write(output, (json.dumps({"time": now(), **result}, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    atomic_write(KB / "tests" / "behavior_tests.json", (json.dumps({"time": now(), **result}, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


def coldstart():
    required = [KB / "START_HERE.md", KB / "CURRENT_STATE.md", KB / "BASELINE.md", KB / "WORKFLOW.md"]
    texts = {path.name: path.read_text(encoding="utf-8") for path in required}
    evidence = read_jsonl(EVIDENCE)
    evidence_paths = [ROOT / Path(record["relative_path"]) for record in evidence if record.get("available")]
    checks = {
        "core_entries_read": all(path.exists() for path in required),
        "current_model_located": "O7P7–N16" in texts["CURRENT_STATE.md"] or "O7P7-N16" in texts["CURRENT_STATE.md"],
        "current_stop_located": "D-P" in texts["CURRENT_STATE.md"] and "凸组合" in texts["CURRENT_STATE.md"],
        "budget_located": "数学总账" in texts["CURRENT_STATE.md"] and "余额" in texts["CURRENT_STATE.md"],
        "authorization_boundary_located": "JP" in texts["WORKFLOW.md"] and "授权" in texts["START_HERE.md"],
        "evidence_paths_resolve": all(path.exists() for path in evidence_paths),
        "d_p_source_present": any("D-P同键零LP静力回验/D-P_完整正载验收.json" in path.as_posix() for path in evidence_paths),
        "convex_source_present": any("完整凸组合验收/完整同姿零载正载凸组合验收.json" in path.as_posix() for path in evidence_paths),
    }
    result = {
        "time": now(),
        "mode": "self_check_only",
        "external_fresh_agent": False,
        "cold_start_external_acceptance": "see separate interview records",
        "checks": checks,
        "passed": all(checks.values()),
        "note": "This run used only the KB entries and indexed source paths. It is an executable cold-start self-check, not an independent new-agent interview.",
    }
    atomic_write(KB / "tests" / "cold_start_self_check.json", (json.dumps(result, ensure_ascii=False, indent=2) + "\n").encode("utf-8"))
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


def handoff():
    core = ["tools/kb.py","tools/verify.py","tools/restore.py","tools/backup.py","backup/PLAN.md","START_HERE.md", "BASELINE.md", "CURRENT_STATE.md", "WORKFLOW.md", "index/SCHEMA.md", "index/evidence.jsonl", "index/study_index.jsonl", "index/events.jsonl", "index/authorizations.jsonl", "index/scan.json", "index/scan_history.jsonl", "index/last_check.json", "tests/synthetic_checks.json", "tests/behavior_tests.json", "tests/cold_start_self_check.json"]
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


def mapped_source(name, base):
    # Frozen lists mix Windows absolute paths and relative paths.
    from pathlib import PureWindowsPath
    path = PureWindowsPath(name)
    if path.is_absolute():
        path = path.relative_to(PureWindowsPath("E:/Paraxis"))
        base = ROOT
    if path.anchor or ".." in path.parts:
        raise ValueError(str(path))
    return base.joinpath(*path.parts)


def task_sources():
    paths = set(F1_TASK_PATHS)
    expected = {}
    refs = read_jsonl(EVIDENCE)+read_jsonl(AUTHOR)
    index = {r["id"]:ROOT/r["relative_path"] for r in refs if r.get("relative_path")}
    frozen = index["evidence:freeze"]
    deps = index["evidence:dual-deps"]
    release = index["evidence:dual-release"]
    for src in [*index.values(),frozen.parent]:
        src.resolve().relative_to(ROOT)
        if src.is_dir():
            paths.update(relative(p) for p in src.rglob("*") if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".zip")
        else:
            paths.add(relative(src))
    paths.update(["Paraxis_KB/index/study_index.jsonl","Paraxis_KB/tools/verify.py"])
    def register(path,r):
        name = relative(path)
        paths.add(name)
        signature = (r["bytes"],r["sha256"].upper())
        if expected.setdefault(name,signature) != signature:
            raise ValueError("conflicting source identity: "+name)
    for r in refs:
        if r.get("sha256"):
            register(index[r["id"]],r)
    supplement = index["evidence:dual-supplement"]
    for src,base in [(deps,deps.parent.parent),(release,release.parent),(supplement,supplement.parent)]:
        for name,r in json.loads(src.read_text("utf-8-sig")).items():
            register(mapped_source(name,base),r)
    a_release = index["evidence:A-release"]
    for name,r in json.loads(a_release.read_text("utf-8-sig")).items():
        register(a_release.parent/name,r)
    for letter in "BCD":
        delivery = index.get(f"evidence:dual-{letter}-delivery")
        if delivery:
            for name, r in json.loads(delivery.read_text("utf-8-sig")).items():
                register(mapped_source(name, delivery.parent), r)
    for r in json.loads(frozen.read_text("utf-8-sig"))["files"].values():
        register(mapped_source(r["path"],ROOT),r)
    return sorted(paths),expected


def handoff_task(task):
    if task != "F1-static":
        raise ValueError(task)
    from verify import verify
    paths, expected = task_sources()
    stamp = datetime.now().astimezone().strftime("%Y%m%dT%H%M%S%z")
    output = KB/"handoff"/"tasks"/f"{task}_{stamp}"
    output.mkdir(parents=True)
    manifest,missing = [],[]
    for rel in paths:
        source = ROOT / rel
        source.resolve().relative_to(ROOT)
        if not source.is_file():
            missing.append(rel)
            continue
        dest = output/"sources"/rel
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(source,dest)
        signature = (source.stat().st_size,sha256(source))
        if signature != expected.get(rel,signature):
            missing.append("version mismatch: "+rel)
        manifest.append(dict(source_relative_path=rel,package_relative_path=dest.relative_to(output).as_posix(),
            bytes=signature[0],source_sha256=signature[1],package_sha256=sha256(dest)))
    package = dict(package_version=KB_VERSION,task=task,created=now(),source_root=str(ROOT),
        included_count=len(manifest),missing_count=len(missing),missing_dependencies=missing,
        snapshot="sources/Paraxis_KB/CURRENT_STATE.md",files=manifest,
        expected_signatures=len(expected),reference_only=["JP conversation registrations","Paraxis_分析Agent2_D-P进度更新与复核意见_v1.0.md"],
        outside_scope=["CAD native files","complete history","solver environment"])
    atomic_write(output/"manifest.json",json.dumps(package,ensure_ascii=False,indent=2).encode())
    atomic_write(output/"README.md", """# F1-static 只读交接
运行 python -X utf8 sources/Paraxis_KB/tools/verify.py 检验包内字节。以 sources 为工程根，从 Paraxis_KB/START_HERE.md、CURRENT_STATE.md 开始。manifest.json 列出原件映射、缺件与仅引用项。历史 E 盘路径按工程根重映射。旧 .writing 仅为故障证据。禁止从包启动研究。清单不授予执行权限，完整性须另与发布者提供的清单摘要核对。
""".encode())
    result = verify(output)
    print(json.dumps(result,ensure_ascii=False))
    if not result["passed"]:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("command", choices=["scan", "check", "selftest", "coldstart", "handoff", "handoff-task"])
    parser.add_argument("--task", default=None, help="task name for handoff-task, currently F1-static")
    args = parser.parse_args()
    command = args.command
    if command == "scan":
        scan()
    elif command == "check":
        raise SystemExit(check())
    elif command == "selftest":
        raise SystemExit(selftest())
    elif command == "coldstart":
        raise SystemExit(coldstart())
    elif command == "handoff-task" or (command == "handoff" and args.task):
        if not args.task:
            raise SystemExit("handoff-task requires --task F1-static")
        handoff_task(args.task)
    else:
        handoff()


if __name__ == "__main__":
    main()
