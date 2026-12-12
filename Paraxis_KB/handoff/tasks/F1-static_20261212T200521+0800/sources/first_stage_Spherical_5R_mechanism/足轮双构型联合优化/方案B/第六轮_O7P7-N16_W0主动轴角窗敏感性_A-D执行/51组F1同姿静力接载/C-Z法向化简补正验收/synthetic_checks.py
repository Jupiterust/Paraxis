"""Run the same embedding/correction interface exclusively on synthetic arrays."""
from copy import deepcopy
from math import fsum
import numpy as np

from meter_lp import HERE,locked,log,reserve,rows,sha,write
from normal_cz import finite_problem,embedded_contact,original_check
import static_lp_candidate as model

def fixture(case):
    # Artificial foot grids and synthetic linear wrench mapping. No F1 pose
    # or source data is read while constructing a force vector in this test.
    coords=np.array([[x,y,-.05] for x in np.linspace(-.1475,.0275,36)
                       for y in np.linspace(-.0475,.0475,20)])
    pts=np.concatenate((coords+[.09,-.19,.05],coords+[.11,.19,.05]))
    sides=np.repeat([0,1],720)
    material=np.ones(1440)*25e-6
    material[np.r_[np.arange(24),720+np.arange(24)]]=0.
    ids=np.flatnonzero((sides==0)&(material>0.))
    fz=np.zeros(1440)
    fz[ids]=147.15/len(ids)
    if case=="error":
        # On the nominal working pressure bound. The cast interval of a
        # corrected basis force must make the bound fail conservatively.
        material[ids[0]]=fz[ids[0]]/(model.PRESSURE*(1-model.PRESSURE_INSET))
    origin=np.r_[fz@pts[:,:2]/fsum(fz),.613]
    G=np.zeros((6,4320))
    for i,at in enumerate(pts):
        ds=at-origin
        G[:,3*i:3*i+3]=np.vstack((np.eye(3),model.skew(ds)))
    weight=np.r_[[0.,0.,-147.15],np.cross(origin,[0.,0.,-147.15])]
    synth=np.zeros((1440,3));synth[:,2]=fz
    q=-np.r_[weight[:3],weight[3:]-np.cross(origin,weight[:3])]
    assert np.max(abs(G@synth.ravel()-q))<1e-12
    K=np.sin(np.arange(72,dtype=float).reshape(12,6)*.74)*.018
    motor=K@G
    g=np.sin(np.arange(12,dtype=float)*.32)*.2
    caps=np.r_[[11.16]*8,[10.]*4]
    m=dict(points=pts,sides=sides,area=material,local=np.tile(coords,(2,1)),Aeq=G,b=q,
           origin=origin,motor_map=motor,gravity=g,caps=caps)
    full=model.setup(m,"Z")
    reduced=finite_problem(full)
    out=np.r_[fz[ids],.15]
    return full,reduced,out,dict(weight_world_origin=weight)


def evaluate(case,versions,raises):
    full,r,y,weight=fixture(case if case=="error" else "normal")
    if case=="normal":
        y[31]+=2e-8 # one admissible balance residual to exercise 3x3 correction
    elif case=="balance":
        y[0]+=.01
    elif case=="pressure":
        # Same moment and normal sum, with a single pressure overrun.
        # Use one tiny pressure cap on a synthetic cell for a clean negative case.
        f=r.embed(y)
        m=deepcopy(full["m"])
        first=r.columns[0]//3
        m["area"][first]=(f[r.columns[0]]-.001)/model.PRESSURE
        full=model.setup(m,"Z"); r=finite_problem(full)
    stage=f"合成_{case}"
    raw=r.embed(y)
    before=write(stage+"_输入.json",dict(mark="synthetic_only",shape=[len(y),len(raw)],
                      active_normal_columns=r.columns,reduced=y,full_raw=raw,
                      force_equilibrium_raw=full["Aeq"]@raw-full["b"],expected_case=case))
    with reserve("synthetic_certificate",stage,input_sha=before) as tok:
        assert rows()[-1]["id"]==tok
        if case in ("balance","pressure"):
            expected="balance exceeds tolerance" if case=="balance" else "pressure or variable bounds"
            problem=raises(lambda:embedded_contact(full,r,y,model,weight),expected)
            verdict=dict(passed=False,rejected_before_correction=True,reason=problem)
        else:
            verdict=embedded_contact(full,r,y,model,weight)
            if case=="normal":
                if not verdict["passed"]:
                    raise AssertionError(str(verdict["issues"]))
                assert verdict["correction"]["one_correction"] and verdict["correction"]["dimension"]==3
                assert np.max(abs(verdict["correction"]["deterministic_delta_N"]))>0.
                assert np.count_nonzero(verdict["full_corrected"][:-1].reshape(-1,3)[:,:2])==0
                assert np.count_nonzero(verdict["full_corrected"][:-1].reshape(-1,3)[~full["active"]])==0
                assert np.max(abs(verdict["wheel_forces_N"]))==0.
                np.testing.assert_array_equal(verdict["full_raw"],raw)
            else:
                assert not verdict["passed"] and verdict["robust_original_LP_bound_overrun"]>1e-7
                assert "conservative original solved bound or inequality" in " ".join(verdict["issues"])
        d=write(stage+"_验收.json",dict(synthetic_only=True,input_sha=before,result=verdict,geometry_passed=False,
                                     may_open_downstream=False,versions=versions()))
        log("CZ_normal_synthetic_case",key=case,output=d,intermediate_input=before)
    return dict(case=case,evidence=d,input=before,pass_expected=(case=="normal"),
                stage=stage+"_验收.json")


def project_smoke():
    lp,r,y,_=fixture("normal")
    x=r.embed(y)
    z=x.copy()
    vec=z[:-1].reshape(-1,3)
    vec[100,0]=.011;vec[120,0]=-.011
    stored=(np.array([-np.inf if a is None else a for a,b in lp["bounds"]]),
            np.array([np.inf if b is None else b for a,b in lp["bounds"]]))
    original_check(lp,z,stored)
    keep=r.embed(z[r.columns])
    diffs=dict(wrench=float(np.max(abs(lp["Aeq"]@(z-keep)))),
               torque=float(np.max(abs(lp["m"]["motor_map"]@(z-keep)[:-1]))),
               objective=float(abs(lp["c"]@(z-keep))))
    assert max(diffs.values())<1e-14
    return diffs


def run(versions,raises):
    rec,=[r for r in rows() if r["event"]=="CZ_normal_archive_pass" and r["versions"]==versions()]
    locked("原C-Z矩阵化简与系数核验.json",rec["evidence"])
    z=[evaluate(c,versions,raises) for c in ("normal","balance","pressure","error")]
    with reserve("synthetic_structure","nominal full-to-normal wrench preservation"):
        proof=project_smoke()
        original,_,_,_=fixture("normal")
        bad=deepcopy(original)
        bad["b"]=bad["b"].copy()
        bad["b"][5]=1e-8
        mismatch=raises(lambda:finite_problem(bad),"Fx/Fy/Mz must be structural zeros")
        shifted=deepcopy(original)
        shifted["m"]["points"][31,2]+=.0001
        plane=raises(lambda:finite_problem(shifted),"not exactly horizontal")
    record=write("C-Z法向化简合成验收.json",dict(versions=versions(),synthetic_only=True,cases=z,
                 full_to_reduced_nominal_smoke=proof,nonzero_mz_rejected=mismatch,
                 noncoplanar_rejected=plane,F1_solve_calls=0,geometry_passed=False,may_open_downstream=False))
    log("CZ_normal_synthetic_pass",evidence=record,versions=versions())
    print("C-Z synthetic evidence",record)
