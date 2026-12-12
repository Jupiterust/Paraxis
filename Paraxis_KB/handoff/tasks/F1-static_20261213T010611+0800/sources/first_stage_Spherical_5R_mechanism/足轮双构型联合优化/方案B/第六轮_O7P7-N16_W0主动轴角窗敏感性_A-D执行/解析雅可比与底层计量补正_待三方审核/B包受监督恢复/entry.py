"""Single B-only entry. Dry modes never enter a project geometry or solve."""
import hashlib
import json
import os
import pickle
from pathlib import Path
import subprocess
import sys
from time import perf_counter_ns, sleep
from types import SimpleNamespace
from uuid import uuid4

import numpy as np

from inventory import HERE, OLD, TAPE, append_file, event, read, records, sha
from recovery_gate import APPROVED, AUTH, SLOT_CAP, Rejected, Slot, load_ledger, preflight_gate
from recovery_runtime import load, make_adapter, RuntimeGuard, target_fingerprint
from closed_error import bounds

SCRIPT_FILES=("resume_supervisor.py","entry.py","recovery_runtime.py","recovery_gate.py","closed_error.py",
              "inventory.py","rest_readback.py","REST双侧冻结基准.json")

def versions():
    return {n:sha((HERE/n).read_bytes()) for n in SCRIPT_FILES}

def dry(mode):
    def protected_probe():
        bookings=[x for x in load_ledger() if x.get("id")==probe_id]
        assert bookings[-1]["event"]=="reserve"
        return True
    book=Slot("empty-"+mode,sha(b"dry"),sha((HERE/"entry.py").read_bytes()),mode="empty")
    with book.open():
        if mode=="timeout":
            with book.reserve("lower_closed","held empty operation"):
                child=subprocess.Popen([sys.executable,"-B","-c","import time; time.sleep(90)"],
                                       creationflags=0x08000000)
                event("empty_descendant",child_pid=child.pid,parent_id=book.parent)
                sleep(90)
            return
        # The real gate and journal are exercised using only dummy operations.
        for kind,n in SLOT_CAP.items():
            for k in range(n):
                with book.reserve(kind,f"dummy-{k}") as probe_id:
                    assert protected_probe()
            try:
                book.blocked(kind,"excess")
            except Rejected:
                pass
            else:
                raise AssertionError("quota test failed")
        for kind in ("legacy_state","difference","root","LP"):
            try:
                book.blocked(kind,"no permission")
            except Rejected:
                pass
            else:
                raise AssertionError("zero quota test failed")
    event("empty_pass",versions=versions(),study_geometry=0,math_calls=0)


def supervised_import():
    from dry_supervisor import process_exited
    rs=load_ledger()
    ok=[x for x in rs if x["event"]=="empty_pass" and x["versions"]==versions()]
    if not ok:
        raise Rejected("matching empty reservation test missing")
    descendants=[x for x in rs if x["event"]=="empty_descendant"]
    if not descendants:
        raise Rejected("matching timeout/child test missing")
    empty=descendants[-1]
    finish=next(x for x in rs if x["run"]==empty["run"] and x["event"]=="exit")
    kill=finish["termination"]
    if not kill or kill["code"]!=0 or not all(process_exited(p) for p in (empty["child_pid"],finish["pid"])):
        raise Rejected("original supervisor process-tree kill unverified")
    event("empty_watchdog_verified",worker_pid=finish["pid"],descendant_pid=empty["child_pid"],versions=versions())
    context=load()
    trace=context["trace"]
    expected_names={"paraxis_staged_paths.py","paraxis_wheel_compliance.py",
                    "脚掌需求数值结果.json","脚掌模型_偏置与被动件复核.json",
                    "P0_姿态与敏感性.json","P0_单足最小电机与提前支持.json"}
    if not expected_names <= {Path(x["path"]).name for x in trace.values()}:
        raise Rejected("actual initialization dependencies incomplete")
    cache=HERE/"B共同E0接口缓存.bin"
    data=pickle.dumps(context["ctx"],protocol=5)
    if cache.exists():
        if cache.read_bytes()!=data:
            raise Rejected("previous zero-geometry E0 cache differs")
    else:
        with cache.open("xb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
    cache_sha=sha(cache.read_bytes())
    record=dict(e0_cache_sha256=cache_sha,versions=versions(), auth=AUTH, direct_count=context["direct_count"],
                transmitted=trace, readback=records, aliases=context["aliases"], physical_calls=0,
                dry_run_id=ok[-1]["run"], empty_timeout_id=empty["run"],
                verified_dead_pids=[finish["pid"],empty["child_pid"]])
    reopened=pickle.loads(cache.read_bytes())
    if (sha(cache.read_bytes())!=cache_sha or not
            np.array_equal(reopened[1][0].row,context["ctx"][1][0].row) or
            any(not np.array_equal(reopened[-1][s][k],context["ctx"][-1][s][k])
                for s in "LR" for k in ("a","branch","axis_sign","e0_q","board_poly_m"))):
        raise Rejected("E0 cache or checked E0 seed cannot be recovered")
    out=append_file("正式入口空验与导入放行.json",record)
    event("entry_pass",fingerprint=out,direct_count=context["direct_count"],transmitted_count=len(trace))
    print("Entry validation passed",context["direct_count"],len(trace),out)


def physical(key):
    all_versions=versions()
    past=[x for x in load_ledger() if x["event"]=="entry_pass"]
    if not past:
        raise Rejected("formal entry preflight missing")
    approval=read(HERE/"正式入口空验与导入放行.json",past[-1]["fingerprint"])
    if approval["versions"]!=all_versions or approval["auth"]!=AUTH:
        raise Rejected("entry versions changed after dry acceptance")
    context=load(frozen_context_sha=approval["e0_cache_sha256"])
    if (context["aliases"]!=approval["aliases"] or
            any(approval["transmitted"].get(k)!=v for k,v in context["trace"].items())):
        raise Rejected("registered import chain differs")
    p,r,ctx,gc=(context[k] for k in ("p","r","ctx","geom_common"))
    a=context["anchors"]
    origin=np.asarray(a["pose"])
    feet=np.asarray(a["kinds"][key]["sole"])
    orientation=np.asarray(a["footorient"])
    ph=target_fingerprint(origin,feet,orientation,context["rest"])
    source=sha((HERE/"正式入口空验与导入放行.json").read_bytes())
    slot=Slot(key,ph,source)
    guard=context["guard"]
    with slot.open():
        adapter=make_adapter(context,slot,origin,feet,orientation)
        guard.slot=slot
        sys.setprofile(guard.trace)
        try:
            with adapter.installed():
                st=r.state_general(ctx,origin,feet)
                if st is None:
                    raise Rejected("archived branch does not close")
                fc=p.m.foot_geometry(st,ctx[-1],True)
                check=gc.check(p,r,ctx,key,st,fc)
        finally:
            sys.setprofile(None)
        design=ctx[1][0]
        check=gc.j(check)
        check["bottom_call_counts"]=guard.entered
        expected=dict(lower_closed=8,planar_inverse=8,n16_inverse=2,n16_proxy=2)
        check["bottom_call_counts_expected"]=expected
        check["archived_left_foot_exact"]=np.array_equal(np.asarray(check["source_key"]["sole"])[0],feet[0])
        check["original_envelope_diagnostic"]=check["error_inputs"]
        check["axes_verified"]=check["axes"]==p.m.NAMES[:8]
        check["n16_physical_issues"]=[]
        check["n16_original_e0"]=[]
        for side,x in zip("LR",fc):
            seed=ctx[-1][side]
            sign=np.einsum("ij,ij->i",seed["physical_outward"],seed["a"])
            physical_a=np.rad2deg(seed["axis_sign"]*x["k"]["theta_rad"])
            if (not np.allclose(sign,seed["axis_sign"],atol=2e-12,rtol=0.) or
                    not np.array_equal(seed["branch"],x["k"]["assembly_sign"]) or
                    not np.allclose(physical_a,x["angle_deg"],atol=1e-10,rtol=0.)):
                check["n16_physical_issues"].append(side)
            check["n16_original_e0"].append(dict(side=side,outward=seed["physical_outward"],axis_sign=seed["axis_sign"],
                        e0_q=seed["e0_q"],branch=seed["branch"],physical_curve_deg=physical_a))
        check=gc.j(check)
        # Preserve original signed values and archived regression before any error-bound decision.
        append_file(f"B恢复_{key}_同帧原始.json",check)
        err=bounds(st,design)
        check["verified_local_error"]=err
        guard_axes=[v for side in err for v in side["angle_deg"]]
        q=np.array(check["original_angles"])
        guides=np.array(guard_axes)
        for w in (49,50,51):
            gs=w-np.abs(q)
            lo=gs-guides
            hi=gs+guides
            check["arches"][str(w)]=dict(nom=gs.tolist(),interval=np.c_[lo,hi].tolist(),
                 min_interval=[float(min(lo)),float(min(hi))],
                 verdict=["入窗" if l>=0 else "超窗" if h<0 else "未决" for l,h in zip(lo,hi)],
                 angle_ok=bool(min(lo)>=0))
        th=np.array(check["theta"])
        theta_guards=np.array([x["theta_guard_deg"] for x in err])
        check["theta_window_guarded_min_deg"]=float(np.min(10-abs(th-90)-theta_guards))
        gaps=[(z["wheel"],z["contact_gap_m"]-err[i//2]["wheel_guard_m"][i%2]) for i,z in enumerate(check["wheels"])]
        check["verified_wheel_lower_m"]=dict(gaps)
        issues=check["hard_other"]
        if check["theta_window_guarded_min_deg"]<0:
            issues.append("theta bound crosses hard window")
        if min(v for _,v in gaps)<=0:
            issues.append("four-wheel gap lower bound")
        if guard.entered!=expected:
            issues.append("primitive count/alias mismatch")
        if check["n16_physical_issues"] or not check["axes_verified"]:
            issues.append("physical axis order or signed branch")
        if not check["archived_left_foot_exact"]:
            issues.append("original contact footprint changed")
        check["gate"]=(not issues and check["ref_pass"] and
                        (key!="F0" or check["arches"]["49"]["angle_ok"]))
        d=append_file(f"B恢复_{key}_主几何.json",check)
        if key=="F0":
            if not check["gate"]:
                raise Rejected(f"F0 mandatory entry check failed: {issues}, {check['ref_difference']}")
            event("f0_pass",key=key,evidence=d,verified_signed_axes=check["axes"])
        event("slot_result_locked",key=key,evidence=d,gate=check["gate"])
        print(key,d,check["gate"],[check["arches"][str(w)]["min_interval"] for w in (49,50,51)],issues)


def main():
    preflight_gate()
    mode,*n=sys.argv[1:]
    if mode in ("empty","timeout") and not n:
        return dry(mode)
    if mode=="import" and not n:
        return supervised_import()
    if mode=="physical" and len(n)==1 and n[0] in APPROVED:
        token=uuid4().hex
        event("reserve",kind="read_recovery",key=f"runtime {n[0]}",id=token)
        status="success"
        try:
            return physical(n[0])
        except BaseException as exc:
            status=f"{type(exc).__name__}: {exc}"
            raise
        finally:
            event("return",kind="read_recovery",id=token,status=status)
    raise Rejected("mode outside signed B scope")

if __name__=="__main__":
    main()
