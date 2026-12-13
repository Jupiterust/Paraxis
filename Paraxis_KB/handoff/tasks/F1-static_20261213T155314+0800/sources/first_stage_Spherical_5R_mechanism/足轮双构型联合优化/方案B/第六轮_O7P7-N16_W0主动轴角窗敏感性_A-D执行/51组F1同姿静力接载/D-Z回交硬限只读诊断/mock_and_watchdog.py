"""No physical dispatcher. Tests a mock pre-operation gate and the real time watchdog."""
from collections import Counter
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from time import perf_counter_ns as tick, sleep
import json
import os
import subprocess
import sys
from uuid import uuid4

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent.parent
MOCK=HERE/"边界模拟持久流水.jsonl"
LIMIT=500


def record(path,row):
    with path.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())


def check_mock():
    # This seam is a counter fixture, not a binding to the native IPX pivot loop.
    tokens=[]
    def operation(n):
        tokens.append(n)
        record(MOCK,dict(event="mock_backend_operation_started",operation=n))
        record(MOCK,dict(event="mock_backend_operation_returned",operation=n))
    for n in range(1,503):
        if len(tokens)>=LIMIT:
            record(MOCK,dict(event="mock_iteration_limit",blocked=n,started=len(tokens),completed=len(tokens)))
            break
        operation(n)
    rows=[json.loads(r) for r in MOCK.read_bytes().splitlines()]
    counts=Counter(r["event"] for r in rows)
    assert tokens==list(range(1,501))
    assert counts=={"mock_backend_operation_started":500,"mock_backend_operation_returned":500,"mock_iteration_limit":1}
    assert rows[-1]["blocked"]==501


def watchdog_dummy():
    p=subprocess.Popen([sys.executable,"-B","-c","import time; time.sleep(90)"],
                       creationflags=0x08000000)
    record(HERE/"空数据子孙 PID.jsonl",dict(pid_self=os.getpid(),pid_child=p.pid))
    sleep(90)


def exited(pid):
    import ctypes
    from ctypes import wintypes
    kernel=ctypes.WinDLL("kernel32",use_last_error=True)
    kernel.OpenProcess.argtypes=(wintypes.DWORD,wintypes.BOOL,wintypes.DWORD)
    kernel.OpenProcess.restype=wintypes.HANDLE
    kernel.WaitForSingleObject.argtypes=(wintypes.HANDLE,wintypes.DWORD)
    kernel.WaitForSingleObject.restype=wintypes.DWORD
    kernel.CloseHandle.argtypes=(wintypes.HANDLE,)
    handle=kernel.OpenProcess(0x00100000,False,pid)
    if not handle:
        return ctypes.get_last_error()==87
    try:
        return kernel.WaitForSingleObject(handle,0)==0
    finally:
        kernel.CloseHandle(handle)


def main():
    check_mock()
    orig=ROOT/"supervisor.py"
    manifest=ROOT/"交付指纹.json"
    expected=json.loads(manifest.read_bytes())["supervisor.py"]["sha256"]
    assert sha256(manifest.read_bytes()).hexdigest().upper()=="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
    assert sha256(orig.read_bytes()).hexdigest().upper()==expected
    spec=spec_from_file_location("archived_supervisor",orig)
    supervisor=module_from_spec(spec)
    spec.loader.exec_module(supervisor)
    supervisor.BASE=HERE
    supervisor.LOG=HERE/"25秒空数据看门狗流水.jsonl"
    started=tick()
    actual=supervisor.child("D","51",uuid4().hex,"mock_and_watchdog.py",["watchdog-dummy"],
                              started+25_000_000_000,env={"DZ_DIAGNOSTIC_ONLY":"1"})
    child,=list(map(json.loads,(HERE/"空数据子孙 PID.jsonl").read_bytes().splitlines()))
    assert actual["termination"]["code"]==0 and actual["pid"]==child["pid_self"]
    assert exited(child["pid_child"]) and exited(child["pid_self"])
    payload=dict(mock_boundary_only=True,native_boundary_instrumented=False,mock_started=500,
        mock_completed=500,mock_501_started=False,mock_exit="mock_iteration_limit",
        watchdog_type="original supervisor, isolated diagnostic tape (not project call ledger)",
        watchdog_configured_s=25.,watchdog_exit="outer_timeout",actual=actual,empty_pids=child,
        tree_exited=True,research_LP=0,archive_pose_read_by_worker=False)
    with (HERE/"空数据边界与看门狗验收.json").open("x",encoding="utf8",newline="\n") as f:
        json.dump(payload,f,indent=2,ensure_ascii=False)
        f.write("\n")
    print("Mock turns 500, mock 501 never started; native hard limit untested; watchdog",actual["elapsed_s"])


if __name__=="__main__":
    if len(sys.argv)==2 and sys.argv[1]=="watchdog-dummy" and os.environ.get("DZ_DIAGNOSTIC_ONLY")=="1":
        watchdog_dummy()
    else:
        main()