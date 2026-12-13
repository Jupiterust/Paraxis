"""Empty process-tree timing test. No solver or project model is imported."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns as tick, sleep
import ctypes
from ctypes import wintypes as w
import json
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent
ROOT = ARCH.parent
DIAG = ARCH / "D-Z回交硬限只读诊断"
OLD_DZ = ARCH / "D-Z原预留槽独立零载"
REVIEW = ROOT / "分析Agent1_D-Z回交硬限只读诊断_独立审核意见_v1.0.md"
EXPECTED = {
    REVIEW: "19540E7C3C0F3583BE1ABACA5AD2C994092EB9357843C272517821BA6A628198",
    DIAG/"交付指纹.json": "5423213318B3F6BA9A3D462839A2B8EB504896890A33096BBFA124EDC0CC79E0",
    DIAG/"空数据边界与看门狗验收.json": "8B2C630AAB20EE438F9B1F450F9322461900DD0DBF694F8E99AD6DCE3C556772",
    OLD_DZ/"D-Z原预留槽持久流水.jsonl": "29D27902D488076941B0A7B8FDE597B0092F1C7562F8D75F24F8B1DFF841DF38"}
TAPE = HERE/"25秒空数据提前终止流水.jsonl"
ARM = HERE/"空数据工人进程树已受控.json"
CAP_NS = 25_000_000_000
TERMINATION_RESERVE_NS = 2_000_000_000
HIDE = 0x08000000
SYNC_AND_QUERY = 0x00101000
ROOT_ACCESS = SYNC_AND_QUERY | 0x0100 | 0x0001
K = ctypes.WinDLL("kernel32",use_last_error=True)


def api(name,types,restype=w.BOOL):
    function = getattr(K,name)
    function.argtypes = types
    function.restype = restype
    return function


CreateJob = api("CreateJobObjectW",(w.LPVOID,w.LPCWSTR),w.HANDLE)
Assign = api("AssignProcessToJobObject",(w.HANDLE,w.HANDLE))
IsInJob = api("IsProcessInJob",(w.HANDLE,w.HANDLE,ctypes.POINTER(w.BOOL)))
Open = api("OpenProcess",(w.DWORD,w.BOOL,w.DWORD),w.HANDLE)
Wait = api("WaitForSingleObject",(w.HANDLE,w.DWORD),w.DWORD)
Close = api("CloseHandle",(w.HANDLE,))
Query = api("QueryInformationJobObject",(w.HANDLE,w.INT,w.LPVOID,w.DWORD,ctypes.POINTER(w.DWORD)))
Terminate = api("TerminateJobObject",(w.HANDLE,w.UINT))
Image = api("QueryFullProcessImageNameW",(w.HANDLE,w.DWORD,w.LPWSTR,ctypes.POINTER(w.DWORD)))


class ProcessList(ctypes.Structure):
    _fields_ = [("assigned",w.DWORD),("listed",w.DWORD),("ids",ctypes.c_size_t*64)]


def active_pids(job):
    data = ProcessList()
    ok(Query(job,3,ctypes.byref(data),ctypes.sizeof(data),None))
    assert data.assigned==data.listed
    return {int(data.ids[i]) for i in range(data.listed)}


def image_name(handle):
    buf = ctypes.create_unicode_buffer(32768)
    size = w.DWORD(len(buf))
    ok(Image(handle,0,buf,ctypes.byref(size)))
    return Path(buf.value).name


class Accounting(ctypes.Structure):
    _fields_ = [
        ("TotalUserTime",ctypes.c_longlong),("TotalKernelTime",ctypes.c_longlong),
        ("ThisPeriodTotalUserTime",ctypes.c_longlong),("ThisPeriodTotalKernelTime",ctypes.c_longlong),
        ("TotalPageFaultCount",w.DWORD),("TotalProcesses",w.DWORD),("ActiveProcesses",w.DWORD),
        ("TotalTerminatedProcesses",w.DWORD)]


def ok(result):
    if not result:
        raise ctypes.WinError(ctypes.get_last_error())
    return result


def job_counts(job):
    data = Accounting()
    used = w.DWORD()
    ok(Query(job,1,ctypes.byref(data),ctypes.sizeof(data),ctypes.byref(used)))
    assert used.value==ctypes.sizeof(data)
    return dict(total=int(data.TotalProcesses),active=int(data.ActiveProcesses))


def same_job(process,job):
    member = w.BOOL()
    ok(IsInJob(process,job,ctypes.byref(member)))
    return bool(member.value)


def stamp(event, at_ns=None, **fields):
    now = tick() if at_ns is None else at_ns
    row = dict(event=event,monotonic_ns=now,**fields)
    with TAPE.open("a",encoding="utf8",newline="\n") as stream:
        stream.write(json.dumps(row,ensure_ascii=False)+"\n")
        stream.flush()
        os.fsync(stream.fileno())
    return row


def save(path,data):
    with path.open("x",encoding="utf8",newline="\n") as stream:
        json.dump(data,stream,ensure_ascii=False,indent=2,allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())


def hashes():
    found = {}
    for path,wanted in EXPECTED.items():
        data = path.read_bytes()
        actual = sha256(data).hexdigest().upper()
        if actual != wanted:
            raise ValueError(f"source fingerprint mismatch: {path}")
        found[str(path)] = dict(sha256=actual,bytes=len(data))
    return found


def child_at(depth):
    if depth not in (0,1,2) or os.environ.get("PARAXIS_EMPTY_WATCHDOG_TEST")!="1":
        raise PermissionError("empty test workers only")
    if depth==0:
        start=tick()
        while not ARM.exists() and tick()-start<8_000_000_000:
            sleep(.01)
        if not ARM.exists():
            raise TimeoutError("parent did not confine the empty root worker")
    child = None
    if depth<2:
        child=subprocess.Popen([sys.executable,"-B",str(Path(__file__).resolve()),"empty-worker",str(depth+1)],
                               cwd=HERE,creationflags=HIDE)
    save(HERE/f"空进程登记_{depth}.json",dict(depth=depth,pid=os.getpid(),
         parent_pid=os.getppid(),child_pid=None if child is None else child.pid))
    sleep(120)


def wait_until(instant):
    while True:
        remaining=instant-tick()
        if remaining<=0:
            return
        sleep(min(remaining/1e9,.25))


def read_tree(root,job,handles,earliest_stop):
    paths=[HERE/f"空进程登记_{i}.json" for i in range(3)]
    while tick()<min(earliest_stop,root["launch_ack_ns"]+8_000_000_000):
        try:
            tree=[json.loads(p.read_bytes()) for p in paths]
        except (FileNotFoundError,json.JSONDecodeError):
            sleep(.025)
            continue
        assert tree[0]["pid"]==root["pid"]
        for i,p in enumerate(tree):
            assert p["depth"]==i
            if i:
                assert tree[i-1]["child_pid"]==p["pid"] and p["parent_pid"]==tree[i-1]["pid"]
                handles[p["pid"]]=ok(Open(SYNC_AND_QUERY,False,p["pid"]))
            assert same_job(handles[p["pid"]],job)
            assert Wait(handles[p["pid"]],0)==258
        assert tree[2]["child_pid"] is None
        pids=active_pids(job)
        state=job_counts(job)
        assert pids.issuperset(handles) and state["active"]==len(pids)
        for pid in sorted(pids.difference(handles)):
            handles[pid]=ok(Open(SYNC_AND_QUERY,False,pid))
            assert same_job(handles[pid],job) and Wait(handles[pid],0)==258
        membership=[dict(pid=pid,image=image_name(handle),script_worker=(pid in {w["pid"] for w in tree}))
                    for pid,handle in sorted(handles.items())]
        return tree,state,membership
    raise TimeoutError("three empty workers were not verified before the termination window")


def test():
    sources=hashes()
    with TAPE.open("x",encoding="utf8"):
        pass
    job=ok(CreateJob(None,None))
    handles={}
    proc=None
    assigned=False
    confirmed=False
    metrics={}
    start=tick()
    deadline=start+CAP_NS
    scheduled=deadline-TERMINATION_RESERVE_NS
    stamp("test_start",start,original_deadline_ns=deadline,planned_request_ns=scheduled,
          clock="time.perf_counter_ns",deadline_interval_s=25.,lead_s=2.,scope="empty fixture")
    try:
        with (HERE/"空根进程控制台.txt").open("xb") as stdout:
            proc=subprocess.Popen([sys.executable,"-B",str(Path(__file__).resolve()),"empty-worker","0"],
                 cwd=HERE,creationflags=HIDE,stdout=stdout,stderr=subprocess.STDOUT,
                 env={**os.environ,"PARAXIS_EMPTY_WATCHDOG_TEST":"1"})
            launch_ack=tick()
            handles[proc.pid]=ok(Open(ROOT_ACCESS,False,proc.pid))
            ok(Assign(job,handles[proc.pid]))
            assigned=True
            assert same_job(handles[proc.pid],job)
            stamp("root_job_assigned",pid=proc.pid,launch_ack_ns=launch_ack,original_deadline_ns=deadline)
            save(ARM,dict(root_pid=proc.pid))
            tree,pre,membership=read_tree(dict(pid=proc.pid,launch_ack_ns=launch_ack),job,handles,scheduled)
            stamp("all_empty_workers_verified",script_workers=tree,all_job_members=membership,job=pre)
            wait_until(scheduled)
            assert proc.poll() is None and job_counts(job)==pre and active_pids(job)==set(handles)
            request=tick()
            if request>=deadline:
                raise TimeoutError("no time remained to request termination")
            killer=subprocess.Popen(["taskkill.exe","/PID",str(proc.pid),"/T","/F"],cwd=HERE,
                creationflags=HIDE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
            requested_ack=tick()
            stamp("termination_request",request,command="taskkill /PID <empty-root> /T /F",
                  target_pid=proc.pid,taskkill_pid=killer.pid,spawn_ack_ns=requested_ack,
                  original_deadline_ns=deadline)
            log,_=killer.communicate(timeout=max(.001,(deadline-tick())/1e9))
            killer_done=tick()
            taskkill_status=killer.returncode
            (HERE/"taskkill原始输出.txt").write_bytes(log)
            stamp("termination_command_return",killer_done,code=taskkill_status)
            while True:
                state=job_counts(job)
                wait_states={str(pid):int(Wait(handle,0)) for pid,handle in handles.items()}
                observation=tick()
                if state["active"]==0 and all(value==0 for value in wait_states.values()):
                    confirmed=True
                    break
                if observation>=deadline:
                    break
                sleep(.002)
            passed=confirmed and observation<=deadline and taskkill_status==0 and state=={"total":pre["total"],"active":0}
            event="full_tree_exit_confirmed" if confirmed else "full_tree_exit_unconfirmed"
            stamp(event,observation,wait_handles=wait_states,job=state,original_deadline_ns=deadline,
                  confirmed_by_deadline=passed)
            metrics=dict(passed=passed,start_ns=start,termination_request_ns=request,
                termination_request_spawn_ack_ns=requested_ack,taskkill_return_ns=killer_done,
                full_tree_exit_confirmed_ns=observation if confirmed else None,
                original_deadline_ns=deadline,planned_termination_request_ns=scheduled,
                request_elapsed_s=(request-start)/1e9,
                confirmation_elapsed_s=(observation-start)/1e9 if confirmed else None,
                confirmation_margin_before_deadline_s=(deadline-observation)/1e9 if confirmed else None,
                taskkill_code=taskkill_status,job_before=pre,job_after=state,retained_process_handle_states=wait_states,
                terminated_script_workers=tree,all_job_members=membership,deadline_s=25.0,lead_s=2.0,
                outcomes=dict(exit_kind="early_wallclock_tree_termination",solver_started=False,iteration_stop=False))
    except BaseException as ex:
        stamp("test_failure",error=f"{type(ex).__name__}: {ex}",original_deadline_ns=deadline)
        metrics=dict(passed=False,error=f"{type(ex).__name__}: {ex}",
                     start_ns=start,original_deadline_ns=deadline)
    finally:
        # Cleanup of the authorized dummy test tree only. It cannot turn a failed test into a pass.
        if not confirmed and proc is not None:
            if assigned:
                Terminate(job,1)
            elif proc.poll() is None:
                proc.kill()
            stamp("cleanup_after_unconfirmed_test",original_deadline_ns=deadline)
        for handle in handles.values():
            Close(handle)
        Close(job)
    finished_sources=hashes()
    assert finished_sources==sources
    metrics.update(monotonic_clock="time.perf_counter_ns",source_fingerprints=sources,
                   study_LP=0,synthetic_LP=0,actual_corrections=0,new_poses=0,
                   old_D_Z_ledger_unchanged=True,round_total=12526,remaining=11474,
                   sealed=["replacement D-Z","C-P","D-P"])
    save(HERE/"25秒空数据复验回执.json",metrics)
    print("Empty timeout test",metrics)
    return int(not metrics["passed"])


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="empty-worker":
        child_at(int(sys.argv[2]))
    elif len(sys.argv)==1:
        raise SystemExit(test())
    else:
        raise PermissionError("empty-data watchdog test only")