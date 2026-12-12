"""Supervise empty/synthetic cases in separate Windows process trees."""
import ctypes
from ctypes import wintypes
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter_ns
from uuid import uuid4

from bottom_meter import Denied, Slot, Tape, rows, sha_bytes
from guarded_adapter import target_fingerprint
from synthetic_cases import fixture
import numpy as np

HERE = Path(__file__).resolve().parent
AUTH = sha_bytes(b"synthetic only")


def process_exited(pid):
    api = ctypes.WinDLL("kernel32", use_last_error=True)
    api.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
    api.OpenProcess.restype = wintypes.HANDLE
    api.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
    api.WaitForSingleObject.restype = wintypes.DWORD
    api.CloseHandle.argtypes = [wintypes.HANDLE]
    handle = api.OpenProcess(0x00100000, False, pid)
    if not handle:
        if ctypes.get_last_error() == 87:
            return True
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        outcome = api.WaitForSingleObject(handle, 3000)
        if outcome not in (0, 258):
            raise ctypes.WinError(ctypes.get_last_error())
        return outcome == 0
    finally:
        api.CloseHandle(handle)


def scope(tape, mode, seconds):
    key = "dry-" + mode
    if mode == "normal":
        neutral = np.broadcast_to(np.eye(3), (2, 3, 3))
        key_sha = target_fingerprint([0., 0., 0., 0., 0., .57], fixture(planar=True)["feet"][0],
                                     neutral, neutral)
    else:
        key_sha = sha_bytes(mode.encode())
    start = Slot.start(tape, key, AUTH, key_sha,
                       perf_counter_ns() + round(seconds * 1e9), "empty")
    cmd = [sys.executable, "-B", str(HERE / "dry_worker.py"),
           mode, str(tape.path), key, AUTH]
    proc = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, encoding="utf8", errors="replace",
                            creationflags=0x08000000)
    tape.event("worker_start", slot=key, worker_pid=proc.pid)
    killed = None
    try:
        out, err = proc.communicate(timeout=max(0, (start["deadline_ns"] - perf_counter_ns()) / 1e9))
    except subprocess.TimeoutExpired:
        kill_started = perf_counter_ns()
        killed = subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"],
                                capture_output=True, timeout=10, creationflags=0x08000000)
        out, err = proc.communicate(timeout=6)
        tape.event("watchdog", slot=key, kill_started_ns=kill_started, kill_return=killed.returncode)
    group = [e for e in rows(tape.path) if e.get("slot") == key]
    booked = {e["id"]: e for e in group if e["event"] == "reserve"}
    returned = {e["id"] for e in group if e["event"] == "return"}
    pending = booked.keys() - returned
    if killed is not None:
        children = [e["child_pid"] for e in group if e["event"] == "descendant"]
        live_check = {str(p): process_exited(p) for p in [proc.pid, *children]}
        for operation in pending:
            tape.event("aborted_reserved", slot=key, id=operation, kind=booked[operation]["kind"],
                       reason="watchdog process tree termination")
        ok = (mode == "timeout" and killed.returncode == 0 and len(children) == 1 and
              all(live_check.values()) and len(pending) == 1 and
              booked[next(iter(pending))]["kind"] == "lower_closed")
        result = dict(tree_confirmed=live_check, reservations_interrupted=len(pending),
                      watchdog_lag_s=(kill_started-start["deadline_ns"])/1e9)
    else:
        ok = mode != "timeout" and proc.returncode == 0 and not pending
        result = json.loads(out.strip().splitlines()[-1]) if ok else dict(stdout=out, stderr=err)
    tape.event("outer_end", slot=key, status="passed" if ok else "failed",
               returncode=proc.returncode, reserved=len(booked))
    if not ok:
        raise RuntimeError(f"{key} failed, {result}")
    return result


def main():
    tag = uuid4().hex[:12]
    tape = Tape(HERE / f"空数据与合成验收流水_{tag}.jsonl")
    try:
        Slot.start(tape, "study-must-be-denied", AUTH, AUTH, perf_counter_ns() + 10**9, "study")
    except Denied as exc:
        tape.event("study_start_blocked", reason=str(exc))
    else:
        raise AssertionError("study launch gate unexpectedly open")
    result = dict(ledger=tape.path.name, normal=scope(tape, "normal", 30),
                  failure=scope(tape, "failure", 30), timeout=scope(tape, "timeout", 3.5),
                  new_study_calls=0)
    (HERE / "空数据与合成验收.json").write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",
                                           encoding="utf8")
    print(json.dumps(result, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
