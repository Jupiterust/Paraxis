"""Supervise the sole C-P call on the tested Windows Job/process-tree clock."""
from pathlib import Path
from time import perf_counter_ns as tick,sleep
from uuid import uuid4
import json
import os
import subprocess
import sys

from worker import (HERE,TEST,AUTH,SLOT,CLOCK_LOG,WORK_LOG,append,fp,obj,rows,save)

sys.path.insert(0,str(TEST))
from empty_watchdog import (CreateJob,Open,Assign,Close,Terminate,Wait,HIDE,
                            ROOT_ACCESS,SYNC_AND_QUERY,active_pids,job_counts,ok,same_job,image_name)


def wait_registration(proc,start):
    p=HERE/"工作进程就绪.json"
    while tick()<start+8_000_000_000 and proc.poll() is None:
        if p.exists():
            return obj(p)
        sleep(.02)
    raise TimeoutError("worker did not reach the protected ready gate")


def capture_members(job,handles):
    for pid in sorted(active_pids(job)):
        if pid not in handles:
            # A member can exit between enumeration and opening its handle.
            handle=Open(SYNC_AND_QUERY,False,pid)
            if handle:
                ok(same_job(handle,job))
                handles[pid]=handle
            elif pid in active_pids(job):
                raise OSError("active Job member could not be opened")
    return dict(counts=job_counts(job),members=[dict(pid=k,image=image_name(v))
                for k,v in handles.items() if Wait(v,0)==258])


def main():
    if rows(CLOCK_LOG) or rows(WORK_LOG):
        raise PermissionError("the one-shot execution has already started")
    card=obj(HERE/"替代C-P_入口核验.json")
    assert card["script_fingerprints"]=={n:fp(HERE/n) for n in ("worker.py","watchdog.py","report.py")}
    assert card["source_fingerprints"][str(AUTH)]==fp(AUTH)
    lock=HERE/"supervisor.running"
    lock.touch(exist_ok=False)
    job=None
    worker=None
    handles={}
    tree_clear=False
    try:
        job=ok(CreateJob(None,None))
        run=uuid4().hex
        start=tick()
        trigger=start+23_000_000_000
        deadline=start+25_000_000_000
        append(CLOCK_LOG,"clock_start",at=start,run=run,request_at_ns=trigger,original_deadline_ns=deadline,
               clock="time.perf_counter_ns",slot=SLOT)
        with (HERE/"替代C-P_原生控制台.txt").open("xb") as out:
            worker=subprocess.Popen([sys.executable,"-B",str(HERE/"worker.py"),"execute"],cwd=HERE,
                stdout=out,stderr=subprocess.STDOUT,creationflags=HIDE,
                env={**os.environ,"PYTHONIOENCODING":"utf-8","PARAXIS_CP_RED_RUN":run,
                     "OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"})
            handles[worker.pid]=ok(Open(ROOT_ACCESS,False,worker.pid))
            ok(Assign(job,handles[worker.pid]))
            assert same_job(handles[worker.pid],job)
            ready=wait_registration(worker,start)
            assert ready=={"run":run,"pid":worker.pid}
            members=capture_members(job,handles)
            assert members["counts"]["active"]==len(members["members"])
            append(CLOCK_LOG,"confined_worker_ready",run=run,root_pid=worker.pid,job=members)
            save("实案监督放行.json",dict(run=run,pid=worker.pid,slot=SLOT,start_ns=start,request_at_ns=trigger,
                 deadline_ns=deadline,authorization_sha256=fp(AUTH)["sha256"]))

            requested=None
            kill_code=None
            while worker.poll() is None and tick()<trigger:
                sleep(.01)
            if worker.poll() is None:
                members=capture_members(job,handles)
                requested=tick()
                if requested>=deadline:
                    raise TimeoutError("no time remained at the 25 second clock boundary")
                killer=subprocess.Popen(["taskkill.exe","/PID",str(worker.pid),"/T","/F"],cwd=HERE,
                                         creationflags=HIDE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
                spawned=tick()
                append(CLOCK_LOG,"termination_request",at=requested,run=run,target_pid=worker.pid,
                       spawn_ack_ns=spawned,original_deadline_ns=deadline,job=members)
                output,_=killer.communicate(timeout=max(.001,(deadline-tick())/1e9))
                kill_code=killer.returncode
                (HERE/"替代C-P_taskkill原始输出.txt").write_bytes(output)
                append(CLOCK_LOG,"termination_command_return",run=run,code=kill_code)
            while True:
                final_counts=job_counts(job)
                states={str(pid):int(Wait(parent,0)) for pid,parent in handles.items()}
                confirmed_at=tick()
                if final_counts["active"]==0 and all(value==0 for value in states.values()):
                    tree_clear=True
                    break
                if confirmed_at>=deadline:
                    break
                sleep(.002)
            time_pass=tree_clear and confirmed_at<=deadline and (requested is None or kill_code==0)
            append(CLOCK_LOG,"whole_tree_exit",at=confirmed_at,run=run,job=final_counts,handles=states,
                   confirmed=tree_clear,passed_deadline=time_pass,original_deadline_ns=deadline,
                   exit_kind="worker_return" if requested is None else "early_time_termination")
            count=sum(r["event"]=="reserve" for r in rows(WORK_LOG))
            assert count<=1
            save("替代C-P_外层监督回执.json",dict(run=run,passed_deadline=time_pass,tree_confirmed=tree_clear,
                 start_ns=start,planned_termination_request_ns=trigger,original_deadline_ns=deadline,
                 termination_requested_ns=requested,whole_tree_confirmation_ns=confirmed_at if tree_clear else None,
                 confirmation_elapsed_s=(confirmed_at-start)/1e9,remaining_at_confirmation_s=(deadline-confirmed_at)/1e9,
                 worker_exit_code=worker.poll(),exit_kind="worker_return" if requested is None else "early_time_termination",
                 taskkill_code=kill_code,job_before=members,job_after=final_counts,handles_at_confirmation=states,
                 actual_LP_reservations=count,math_total=12528+count))
            print("C-P outer clock",time_pass,"completed at",(confirmed_at-start)/1e9,
                  "LP reservations",count,"exit",worker.poll())
            return int(not time_pass or requested is not None or worker.poll()!=0)
    except BaseException as e:
        append(CLOCK_LOG,"watchdog_stop",error=f"{type(e).__name__}: {e}")
        print(type(e).__name__,str(e))
        return 1
    finally:
        if not tree_clear and job and worker:
            Terminate(job,1)
            if worker.poll() is None:
                worker.kill()
            append(CLOCK_LOG,"fallback_cleanup",owned_C_P_job_only=True,target_pid=worker.pid)
        for h in handles.values():
            Close(h)
        if job:
            Close(job)
        lock.unlink()


if __name__=="__main__":
    raise SystemExit(main())