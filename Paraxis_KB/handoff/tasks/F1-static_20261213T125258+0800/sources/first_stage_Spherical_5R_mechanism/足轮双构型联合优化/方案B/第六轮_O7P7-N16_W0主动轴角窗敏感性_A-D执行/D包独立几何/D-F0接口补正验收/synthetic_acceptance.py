"""Exercise the proposed production handoff without opening a physical slot."""
import copy
import math
import os
from pathlib import Path
import subprocess
from time import sleep
from types import SimpleNamespace

import numpy as np

from d_handoff import LEG_ORDER,SCHEMA,positions,reopen_raw
from meter_d import ARCHIVE,B,HERE,CAP,Slot,events,log,op,sha,write

FROZEN_ERROR_SHA="86F2FDDEB6591032DCA0A46085C0A6173DE8506D78E1AD696C505F44B95DA7F0"
AUTH_SHA="E154ECB748FA85BD38E531EEE05CF848486248637E7445C5196F8F00721510FC"
ANALYSIS_SHA="242270AC0747C893D0BBF474406DF268EAE18A87250CA31623D6865F8827CF50"
FILES=("entry_d_candidate.py","independent_geometry.py","d_handoff.py","meter_d.py",
       "synthetic_acceptance.py","supervise_repair.py")


def version():
    return {f:sha((HERE/f).read_bytes()) for f in FILES}


def error_consumer():
    frozen=B/"closed_error.py"
    blob=frozen.read_bytes()
    if sha(blob)!=FROZEN_ERROR_SHA:
        raise ValueError("frozen uncertainty function does not match signed fingerprint")
    env={"__file__":str(frozen)}
    exec(compile(blob,str(frozen),"exec"),env)
    return env["bounds"]


def must_deny(fn,want):
    try:
        fn()
    except (PermissionError,ValueError) as exc:
        if want not in str(exc):
            raise
        return str(exc)
    raise AssertionError("expected fail-closed rejection")


def reserve_once(slot,kind,stage):
    with slot.measure(kind,stage):
        row=events()[-1]
        assert row["event"]=="reserve" and row["kind"]==kind and row["parent_id"]==slot.parent


def stay_open(key):
    with Slot(key,sha(b"unauthorized D fixture")).open():
        raise AssertionError("opened a physical key during test")


def synthetic_card(closure):
    # Distinct L/R normals and targets. No robot source values used in the fixture.
    axes=np.eye(3)
    forward=axes[0]
    origins=np.array([[0.,-.22,.8],[0.,.22,.8]])
    board_targets=np.array([[0.,-.22,.050],[.012,.22,.054]])
    sole_vertices=np.array([[-.061,-.032,-.050],[.071,-.032,-.050],[.071,.032,-.050],[-.061,.032,-.050]])
    material=board_targets[:,None,:]+sole_vertices
    orientation=np.broadcast_to(axes,(2,3,3)).copy()
    data=[]; wheels=[]; anchor=[]; q=[]
    f=.43
    for i,(side,roll) in enumerate(zip(LEG_ORDER,(-.08,.14))):
        zhat=np.array([0.,math.sin(roll),-math.cos(roll)])
        n0=np.cross(zhat,forward)
        c=.28*zhat-.30*forward
        d=.09*zhat+.18*forward
        e=.73*zhat
        p=c+f*(e-c)
        w=c+.51*(e-c)
        aux=c+.21*(e-c)
        points=origins[i]+np.array([c,d,p,e,w,aux])
        data.append(dict(side=side,n=n0,xyz=points,p_root=(-.21 if side=="L" else -.19)))
        anchor.append(points[3])
        q.append([[math.atan2(x[0],-x[2]),math.atan2(math.hypot(x[0],x[2]),x[1])] for x in (c,d)])
        for tag,j,rad in (("WM",4,.08),("WA",5,.054)):
            center=points[j]
            coords=center-rad*axes[2]+np.array([[-.01,0,0],[.01,0,0]])
            wheels.append(dict(wheel=f"{tag}-{side}",contact_xyz_m=coords))
    cfg=SimpleNamespace(lengths=(math.hypot(.28,.30),math.hypot(.09,.18),math.hypot(.45,.30),
                                float(np.linalg.norm(p-d))),row=(0,0,0,0,f),
                        wheel_ratio=.51,caster_offset=(-.017,-.035),radius=.08,aux_radius=.054)
    frame=dict(frames=data,origins=origins,world_R=axes,target=np.array(anchor),closure_m=closure)
    drive=dict(signed_deg=[-1.,2.,-3.,4.,.7,-.8,.9,-1.1],q=np.array(q),
               native_axis_evidence=[[{"closure_root":-1},{"closure_root":-1}],[{"closure_root":-1},{"closure_root":-1}]])
    cranks={"L":dict(physical_deg=[3.,-4.],assembly_branch=[-1,1]),
            "R":dict(physical_deg=[-5.,6.],assembly_branch=[1,-1])}
    body=np.array([0.,0.,0.,0.,0.,.8])
    return body,board_targets,orientation,material,frame,drive,cranks,wheels,[],cfg


def dry(mode):
    k="golden-empty-"+mode
    with Slot(k,sha(b"empty D repair acceptance"),empty=True).open() as slot:
        if mode=="timeout":
            with slot.measure("circle_frame","empty with descendant"):
                child=subprocess.Popen([os.sys.executable,"-c","import time; time.sleep(90)"],
                                       creationflags=0x08000000)
                log("D_repair_dummy_child",child_pid=child.pid,parent_id=slot.parent,versions=version())
                sleep(90)
            raise AssertionError("watchdog did not terminate the worker")
        outcomes=[]
        for kind,n in CAP.items():
            for i in range(n):
                reserve_once(slot,kind,f"dry-{i}")
            outcomes.append(must_deny(lambda:reserve_once(slot,kind,"over quota"),"exceeds quota"))
        for kind in ("LP","root","difference","legacy_geometry"):
            outcomes.append(must_deny(lambda:reserve_once(slot,kind,"zero scope"),"exceeds quota"))
        for key in ("D-F0","D-F1","D-49"):
            outcomes.append(must_deny(lambda:stay_open(key),"limited to empty and synthetic"))
        outcomes.append(must_deny(lambda:log("D-F0_pass",key="fixture"),"physical verdict disabled"))
    with Slot("golden-empty-failure-count",sha(b"synthetic debit"),empty=True).open() as slot:
        try:
            with slot.measure("crank_closure","charged-failure"):
                raise ValueError("controlled empty failure")
        except ValueError:
            pass
        duplicate=must_deny(lambda:reserve_once(slot,"crank_closure","charged-failure"),"already used")
        reserve_once(slot,"crank_closure","one remaining")
        overflow=must_deny(lambda:reserve_once(slot,"crank_closure","third attempt"),"exceeds quota")
    card=dict(versions=version(),caps=CAP,negative_case_denials=outcomes,
              debit_after_failure=[duplicate,overflow],physical_geometry=0)
    evidence=write("D接口空数据验收.json",card)
    log("D_repair_dry_pass",sha256=evidence,versions=version())


def report_case(commit,error,tag,closure,expect_failure):
    values=synthetic_card(closure)
    norms_expected=np.stack([r["n"] for r in values[4]["frames"]])
    axes_expected=[-1.,2.,-3.,4.,.7,-.8,.9,-1.1,3.,-4.,-5.,6.]
    name=f"{tag}_独立原始几何.json"
    result={}
    tok=None
    def caller(state,design):
        batch=state["st"]["gg"]["norm"]
        assert isinstance(batch,np.ndarray) and batch.shape==(1,2,3) and batch.dtype==np.float64
        np.testing.assert_array_equal(batch[0,0],norms_expected[0])
        np.testing.assert_array_equal(batch[0,1],norms_expected[1])
        assert not np.array_equal(batch[0,0],batch[0,1])
        locked,=[r for r in events() if r["event"]=="D_synthetic_raw_lock" and r["parent_id"]==tok]
        digest=locked["raw_sha256"]
        card=reopen_raw(name,digest)
        np.testing.assert_array_equal(card["twelve_axis_deg"],axes_expected)
        np.testing.assert_array_equal(card["material_world"],values[3])
        np.testing.assert_array_equal(card["footprint_world"],values[1])
        for w,z in zip(card["wheels"],values[7]):
            np.testing.assert_array_equal(w["contact_xyz_m"],z["contact_xyz_m"])
        assert card["geom"]["frames"][0]["p_root"]==-.21 and card["geom"]["frames"][1]["p_root"]==-.19
        assert card["cranks"]["L"]["assembly_branch"]==[-1,1]
        assert card["cranks"]["R"]["assembly_branch"]==[1,-1]
        record=events()[-1]
        assert record["event"]=="reserve" and record["kind"]=="closure_error"
        assert locked["at_ns"] < record["at_ns"]
        result.update(raw_sha256=digest,raw_file=name,consumed_shape=list(batch.shape),
                      ordered_normal_components=batch[0].copy(),closure_before_error_s=(record["at_ns"]-locked["at_ns"])/1e9)
        return error(state,design)
    try:
        with Slot(tag,sha(b"fixture only"),empty=True).open() as slot:
            tok=slot.parent
            digest,bound=commit(slot,tag,"synthetic closed handoff",*values,caller)
            assert digest==result["raw_sha256"]
            assert bound[1]["wheel_guard_m"][0]>bound[0]["wheel_guard_m"][0]>0.
            result["bound_by_physical_leg"]=dict(zip(LEG_ORDER,bound))
    except ValueError as exc:
        if not expect_failure or "14 mm offset map lacks local contraction evidence" not in str(exc):
            raise
        result["failure"]=str(exc)
    else:
        assert not expect_failure
    assert result.get("raw_sha256")
    after=reopen_raw(name,result["raw_sha256"])
    assert after["geometry_passed"] is False and after["schema"]==SCHEMA
    assert after["synthetic"] is True and after["evidence_level"]=="raw_before_uncertainty_and_comparison"
    for r in events():
        if r.get("key")==tag:
            assert r["event"] not in ("D-F0_pass","D-F1_pass","D_raw_lock","D_inputs_pass")
    blocked=[r for r in events() if r["event"]=="D_synthetic_error_blocked" and r.get("key")==tag]
    assert bool(blocked)==expect_failure
    if blocked:
        assert blocked[0]["raw_sha256"]==result["raw_sha256"] and not blocked[0]["geometry_passed"]
    result.update(readback_after_execution_sha256=sha((HERE/name).read_bytes()),geometry_passed=False,
                  classified_as="synthetic error-path acceptance" if expect_failure else "synthetic consumer-path acceptance")
    return result


def run(mode,commit):
    if mode in ("dry","timeout"):
        return dry(mode)
    if mode!="synthetic":
        raise ValueError("unsupported empty/synthetic mode")
    with op("D_repair_input_read","JP approval + frozen error implementation only"):
        scope=ARCHIVE.parent
        auth=scope/"D-F0接口补正与合成验收_JP授权登记.md"
        opinion=scope/"分析Agent1_D-F0接口停点与恢复条件_独立审核意见_v1.0.md"
        assert sha(auth.read_bytes())==AUTH_SHA and sha(opinion.read_bytes())==ANALYSIS_SHA
        error=error_consumer()
    # Exercise schema boundary directly rather than consuming an explicit slot.
    with op("D_repair_schema_test","shape, side labels and nonfinite entries"):
        v=synthetic_card(0.)
        frame,drive=v[4:6]
        negative=[]
        for mode in ("missing","swapped","duplicate","shape","nonfinite"):
            f=copy.deepcopy(frame)
            if mode=="missing":
                f["frames"].pop()
            elif mode=="swapped":
                f["frames"].reverse()
            elif mode=="duplicate":
                f["frames"][1]["side"]="L"
            elif mode=="shape":
                f["frames"][1]["n"]=f["frames"][1]["n"][:,None]
            else:
                f["frames"][0]["n"][2]=np.nan
            want={"missing":"physical L,R","swapped":"physical L,R","duplicate":"physical L,R",
                  "shape":"inhomogeneous","nonfinite":"requires finite"}[mode]
            negative.append(dict(kind=mode,reason=must_deny(lambda:positions(f,drive),want)))
    success=report_case(commit,error,"合成正常",2e-10,False)
    failure=report_case(commit,error,"合成传播失败",.001,True)
    card=dict(versions=version(),authorization_sha256=AUTH_SHA,frozen_error_sha256=FROZEN_ERROR_SHA,
              left_right_normals_verified=True,numerical_consumer_success=success,expected_consumer_error=failure,
              invalid_schema_denials=negative,B_comparison_calls=0,physical_geometry=0,LP=0,CAD=0)
    d=write("D接口合成数据验收.json",card)
    log("D_repair_synthetic_pass",sha256=d,versions=version())
    print("Synthetic handoff verified",d,success["raw_sha256"],failure["raw_sha256"])
