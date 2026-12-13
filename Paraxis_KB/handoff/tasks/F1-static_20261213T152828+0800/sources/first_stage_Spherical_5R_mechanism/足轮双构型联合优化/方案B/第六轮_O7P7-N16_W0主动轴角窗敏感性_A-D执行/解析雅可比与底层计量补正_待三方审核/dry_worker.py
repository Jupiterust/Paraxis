import hashlib, json, sys, time, subprocess,os
from contextlib import contextmanager
from dataclasses import replace
from types import SimpleNamespace
from pathlib import Path

import numpy as np

from analytic_state import static_state, GeometryEvidenceError, differentiate_leg
from bottom_meter import Tape, Slot, Denied, rows
from import_fence import synthetic_check
from guarded_adapter import Adapter, distance_components_from_points
from synthetic_cases import DESIGN, GROUPS, PHASE, fixture, circle_differential, design_like


def deny(fn):
    try:
        fn()
    except Denied as e:
        return str(e)
    raise AssertionError("forbidden work reached the implementation")


def all_checks(slot):
    t=fixture()
    v=static_state(DESIGN,t,GROUPS,PHASE)
    diff_j=[];diff_aa=[]
    for i in range(2):
        j,a=circle_differential(DESIGN,t["q"][0,i],t["points"][0,i],t["hip"][0,i],
                                t["norm"][0,i],t["world_R"][0])
        diff_j.append(float(np.max(abs(j-v["J"][i]))))
        diff_aa.append(float(np.max(abs(a-v["AA"][i]))))
    assert max(diff_j+diff_aa)<1e-12

    def wrong_branch_rejected():
        n=t["norm"][0,0].copy()
        try:
            differentiate_leg(replace(DESIGN,branch=-DESIGN.branch),t["q"][0,0],t["points"][0,0],t["hip"][0,0],n,t["world_R"][0])
        except GeometryEvidenceError as exc:
            return "wrong or ambiguous P circle branch" in str(exc)
        return False

    assert wrong_branch_rejected()
    z=fixture(planar=True)
    fdef=design_like()
    count=dict(lower=0,planar=0,inverse=0,part=0,legacy=0)
    def orig_leg(d,q):
        assert rows(slot.tape.path)[-1]["kind"]=="lower_closed"
        count["lower"]+=1
        return z["points"]

    def stale(*args,**kwargs):
        count["legacy"]+=1
        raise AssertionError("legacy finite-difference body started")

    def inv(g,q):
        assert rows(slot.tape.path)[-1]["kind"]=="n16_inverse"
        count["inverse"]+=1
        return g["side"]

    def part(g,f,k,peer,n=1025):
        assert rows(slot.tape.path)[-1]["kind"]=="n16_proxy"
        count["part"]+=1
        return g["side"]

    c=SimpleNamespace(leg_geometry=orig_leg)
    def nominal_inverse(params,targets):
        assert rows(slot.tape.path)[-1]["kind"]=="planar_inverse"
        count["planar"]+=1

    planar=SimpleNamespace(inverse=nominal_inverse)
    def lat_model(x,sc,feet):
        planar.inverse(np.zeros((2,10)),np.zeros((2,2)))
        c.leg_geometry(fdef,z["q"])
        return {k:v.copy() for k,v in z.items()} | {"reg":np.array([True])}
    lat=SimpleNamespace(s=SimpleNamespace(m=c),k=planar,geometry=lat_model)
    sup=SimpleNamespace(static_state=stale)
    aud=SimpleNamespace(m=c,distance_components=stale,PROJECTED_3D=("a","b","mainwheel_DP"))
    diff=SimpleNamespace(inverse=inv)
    cpe=SimpleNamespace(geometry=part)
    @contextmanager
    def unchanged(*args):yield
    def tyre(x,n,r,w):return x-np.array([0,0,r])
    geo=SimpleNamespace(lat=lat,audit3=aud,support=sup,geometry=stale,state=stale,
                        historical_geometry=unchanged,tyre=tyre)
    nominal=np.array([0.,0.,0.,0.,0.,.57]);feet=z["feet"][0]
    I=np.broadcast_to(np.eye(3),(2,3,3))
    close=Adapter(slot,c,geo,diff,cpe,GROUPS,PHASE,nominal,feet,I,I)
    denials=[deny(lambda:Adapter(slot,c,geo,diff,cpe,GROUPS,PHASE,nominal,feet+1e-5,I,I))]
    scenario=SimpleNamespace(height=nominal[5])
    with close.installed():
        denials.append(deny(lambda:sup.static_state(z,scenario)))
        denials.append(deny(lambda:aud.distance_components(fdef,z["q"])))
        denials.append(deny(lambda:c.leg_geometry(fdef,z["q"])))
        denials.append(deny(lambda:geo.geometry(fdef,np.r_[nominal[:5]+1e-6,0,0],scenario,feet)))
        denials.append(deny(lambda:lat.geometry(np.zeros(7),scenario,feet)))
        denials.append(deny(lambda:slot.blocked("root","dummy request")))
        denials.append(deny(lambda:slot.blocked("LP","dummy request")))
        for i in range(4):
            neutral=geo.geometry(fdef,np.r_[nominal[:5],0.,0.],scenario,close.expected_feet)
            assert np.linalg.norm(close.selected_twist)<1e-11
            # The same frozen input must not be perturbed to "improve" the Jacobian.
            if i==0:
                denials.append(deny(lambda:geo.geometry(fdef,np.r_[nominal[:5],1e-6,0.],scenario,close.expected_feet)))
            final=geo.geometry(fdef,np.r_[nominal[:5],close.selected_twist],scenario,close.expected_feet)
        assert close.frames==8
        st=geo.state(fdef,final,scenario)
        assert st["analytic_evidence"]["numeric_pose_probes"]==0
        for s in "LR":
            assert diff.inverse(dict(side=s),None)==s
            assert cpe.geometry(dict(side=s),None,None,None)==s
        denials.append(deny(lambda:diff.inverse(dict(side="R"),None)))
        denials.append(deny(lambda:cpe.geometry(dict(side="L"),None,None,None,n=2049)))
        denials.append(deny(lambda:geo.geometry(fdef,np.r_[nominal[:5],0.,0.],scenario,feet)))
    denials.append(deny(lambda:slot.blocked("lower_closed","ninth lower primitive")))
    assert count==dict(lower=8,planar=8,inverse=2,part=2,legacy=0)
    assert c.leg_geometry is orig_leg and sup.static_state is stale

    c1=distance_components_from_points(fdef,z["points"],z["hip"])
    w=np.array([[0.,1.,0.],[1.,0.,0.],[0.,0.,-1.]])
    shift=np.array([.7,-.6,.2])
    c2=distance_components_from_points(fdef,z["points"]@w+shift,z["hip"]@w+shift)
    assert np.max(abs(c1-c2))<1e-12
    print(json.dumps(dict(pass_=True,derivative_comparison_m_per_rad=max(diff_j),
          angular_comparison_rad_per_rad=max(diff_aa),synthetic_wrong_branch_rejected=True,
          in_slot_primitive_counts=count,blocked=denials,
          synthetic_import_fence=synthetic_check(),actual_project_geometry=0,LP=0,roots=0,CAD=0),ensure_ascii=False))


def timeout_checks(slot):
    with slot.reserve("lower_closed","iter-1 pending"):
        # Both children are purely empty, with no research imports or data.
        p=subprocess.Popen([sys.executable,"-c","import time; time.sleep(90)"],creationflags=0x08000000)
        slot.tape.event("descendant",slot=slot.slot_id,child_pid=p.pid)
        time.sleep(90)


def failure_checks(slot):
    try:
        with slot.reserve("lower_closed","synthetic failure"):
            raise ValueError("synthetic failure is charged")
    except ValueError:
        pass
    # A fresh instance must read the already charged failure from disk.
    second=Slot(slot.tape,slot.slot_id,slot.source_sha)
    assert "duplicate_stage" in deny(lambda:second.blocked("lower_closed","synthetic failure"))
    for i in range(7):
        with second.reserve("lower_closed","empty-"+str(i)):pass
    # After reopening, the overflow is intercepted before worker execution.
    assert "kind_limit" in deny(lambda:Slot(slot.tape,slot.slot_id,slot.source_sha).blocked("lower_closed","ninth"))
    print(json.dumps(dict(failure_charged=True,reopen_enforces_cap=True)))


if __name__=="__main__":
    mode,path,key,auth=sys.argv[1:]
    slot=Slot(Tape(path),key,auth)
    {"normal":all_checks,"timeout":timeout_checks,"failure":failure_checks}[mode](slot)
