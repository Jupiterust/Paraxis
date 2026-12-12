"""Entry for the original four F1 slots. No CAD, roots or pose changes."""
from collections import Counter
import ctypes
from ctypes import wintypes
from pathlib import Path
import os,subprocess,sys
from time import perf_counter_ns,sleep

import numpy as np
from scipy import sparse

from meter_lp import HERE,OLD,F0,F1,LOG,SLOTS,AUTH,authorize,deny,hashbytes,locked,log,read,ready,reserve,rows,sha,write
from fixed_inputs import Files,geometry_helpers,static_inputs
from mechanics import AXES,assemble,configure,lower,weight_book
from static_lp import certify,setup,maxabs,PRESSURE,PRESSURE_INSET,FRIC_INSET,BETA,QUERY_INSET,COP_INSET,MARGIN_INSET


def versions():
    return {name:sha(HERE/name) for name in ("entry_lp.py","supervise_lp.py","meter_lp.py","fixed_inputs.py",
             "mechanics.py","static_lp.py")}


def registration():
    with reserve("read_only","signed F1 sources and entry fingerprint"):
        f=Files()
        proof=write("51组入口与授权指纹.json",
                     dict(versions=versions(),authorization=AUTH,direct_count=len(f.direct),sources=f.actual))
        log("F1_static_registered",evidence=proof)
        print("entry registered",proof)


def check_registration():
    last=[r for r in rows() if r["event"]=="F1_static_registered"][-1]
    v=locked("51组入口与授权指纹.json",last["evidence"])
    assert v["versions"]==versions() and v["authorization"]==AUTH


def dry(label):
    check_registration()
    if label=="timeout":
        with reserve("empty_only","timeout tree"):
            p=subprocess.Popen([sys.executable,"-c","import time; time.sleep(90)"],creationflags=0x08000000)
            log("F1_dummy_descendant",pid_child=p.pid,versions=versions())
            sleep(90)
        return
    sample="C-Z" if label=="C-dry" else "D-Z"
    with reserve("empty_only",label) as tok:
        assert rows()[-1]["id"]==tok
        for q in (sample,"C-49","D-49","D-F1","C-P","D-P"):
            try:authorize(q)
            except PermissionError:pass
            else:raise AssertionError("empty child opened real LP")
    log("F1_static_dry_pass",label=label,versions=versions())


def exited(pid):
    k=ctypes.WinDLL("kernel32",use_last_error=True)
    k.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD]
    k.OpenProcess.restype=wintypes.HANDLE
    k.WaitForSingleObject.argtypes=[wintypes.HANDLE,wintypes.DWORD]
    k.WaitForSingleObject.restype=wintypes.DWORD
    k.CloseHandle.argtypes=[wintypes.HANDLE]
    h=k.OpenProcess(0x00100000,False,pid)
    if not h:return ctypes.get_last_error()==87
    try:return k.WaitForSingleObject(h,3000)==0
    finally:k.CloseHandle(h)


def arrays_out(name,**data):
    p=HERE/name
    with p.open("xb") as f:
        np.savez_compressed(f,**data)
        f.flush();os.fsync(f.fileno())
    return sha(p)


def prep():
    check_registration()
    hist=rows()
    ds=[r for r in hist if r["event"]=="F1_static_dry_pass" and r["versions"]==versions()]
    assert {r["label"] for r in ds}=={"C-dry","D-dry"}
    child,=[r for r in hist if r["event"]=="F1_dummy_descendant" and r["versions"]==versions()]
    outcome,=[r for r in hist if r["event"]=="exit" and r["run"]==child["run"]]
    killed=[outcome["pid"],child["pid_child"]]
    assert outcome["termination"]["code"]==0 and all(exited(p) for p in killed)
    with reserve("read_only","fixed D-F1 raw and two independently assembled force models"):
        src=Files()
        raw=static_inputs(src)
        helpers=geometry_helpers(src)
        geometry=lower(raw,helpers)
        feet=configure(raw,helpers,geometry)
        mass=weight_book(raw,geometry,feet)
        M={a:assemble(raw,helpers,geometry,feet,mass,a) for a in "CD"}
        C,D=M["C"],M["D"]
        comparisons={k:maxabs(C[k]-D[k]) for k in ("points","local","area","sides","motor_map","gravity")}
        # Verify balance rows with explicit change of reference from C's CG to world D origin.
        G=np.vstack((C["Aeq"][:3],C["Aeq"][3:]+np.cross(mass["cg"],C["Aeq"][:3].T).T))
        comparisons["force_and_origin_moment_rows"]=maxabs(G-D["Aeq"])
        print("same-pose model comparison",comparisons,"gravity",C["gravity"],D["gravity"],"CG",mass["cg"],flush=True)
        assert max(comparisons.values())<1e-10
        # On Z the resultant is fixed by total equilibrium. This algebra records the unavoidable drive effort.
        Wd=D["b"]
        Dleft=D["wrench_maps"][0]
        unique=-D["gravity"].copy()
        unique[:4]-=Dleft["leg_contact"]@Wd
        unique[8:10]-=Dleft["ankle_contact"]@Wd
        potential=dict(world_resultant=Wd,unique_torque_Nm=unique,margin_Nm=D["caps"]-abs(unique))
        files={}
        for name,m in M.items():
            files[name]=arrays_out(f"{name}_同姿冻结力学矩阵.npz",**{k:v for k,v in m.items() if k not in
                                  ("mode","wrench_maps")})
        context=write("F1同姿质量与支承接口原量.json",dict(feet=feet,mass=mass,pose_key=raw["pose_key"],
              D_F1_raw_sha256=raw["raw_sha"],D_F1_pose_card=raw["raw"]["original_body"],
              footprints=raw["raw"]["footprint_world"],twelve_axis_labels=AXES,twelve_axis_angles_deg=raw["raw"]["twelve_axis_deg"],
              fixed_wheel_gap_lower_m=raw["result"]["min_wheel_gap_lower_m"],
              direct_independent_limb_difference=geometry[-1],zero_load_unique_effort=potential))
        report=write("F1静力入口验收.json",dict(versions=versions(),static_assets=files,fixed_pose_context=context,
            comparisons=comparisons,source_digests=src.actual,killed_empty_processes=killed,pose_key=raw["pose_key"],
            coordinate_conventions={"C":"finite polygon clipping and contact velocities, moments about whole-body CG",
                  "D":"independent rectangular material subtraction, [I;[p]x] and separate rigid wrenches about world origin"},
            guards=dict(friction_inset=FRIC_INSET,pressure_inset=PRESSURE_INSET,positive_query_inset_N=QUERY_INSET,
                        cop_inset_m=COP_INSET,capacity_fraction_inset=MARGIN_INSET)))
        log("F1_static_preflight_pass",evidence=report)
        print("preflight",report,"C-Z unique torque",unique,"left overcapacity",max(0.,float(-min(potential["margin_Nm"]))))


def unpack_context(data):
    feet=data["feet"]
    for f in feet:
        for k in ("q","R","E","D_U","D_V","Jp","Jp_independent","yaw_axis_world"):
            f[k]=np.asarray(f[k])
        for k in ("a","e","o","physical_outward","axis_sign","F","center","L","sole_points"):
            f["g"][k]=np.asarray(f["g"][k])
        for k in ("theta_rad","c_m","p_m"):
            f["k"][k]=np.asarray(f["k"][k])
        for part in f["new_parts"]:
            for k in ("r","local","D"):part[k]=np.asarray(part[k])
    return data["mass"],feet


def model_load(entry,branch):
    p=HERE/f"{branch}_同姿冻结力学矩阵.npz"
    assert sha(p)==entry["static_assets"][branch]
    with np.load(p,allow_pickle=False) as fs:
        m={k:fs[k] for k in fs.files}
    m["mode"]=branch
    return m


def raw_numbers(v):
    # HiGHS uses infinity for slack against an unbounded variable.
    # JSON keeps those values explicit while still refusing non-finite physical forces.
    def item(x):
        if np.isposinf(x):
            return "+Infinity"
        if np.isneginf(x):
            return "-Infinity"
        if np.isnan(x):
            return "NaN"
        return float(x)
    return [item(x) for x in v]


def solver_card(r):
    ans=dict(success=bool(r.success),status=int(r.status),message=str(r.message),
             iterations=int(r.nit),crossover_iterations=int(r.get("crossover_nit",0) or 0))
    if r.x is not None:
        ans["x"]=r.x
        ans["objective"]=float(r.fun)
        for key in ("eqlin","ineqlin","lower","upper"):
            ans[key]=dict(residual=raw_numbers(r[key]["residual"]),marginals=raw_numbers(r[key]["marginals"]))
    return ans


def solve(key):
    authorize(key)
    check_registration()
    last=[r for r in rows() if r["event"]=="F1_static_preflight_pass"][-1]
    ent=locked("F1静力入口验收.json",last["evidence"])
    assert ent["versions"]==versions()
    branch,kind=key.split("-")
    with reserve("read_only",key,step="bind signed matrices and fixed pose"):
        m=model_load(ent,branch)
        context=locked("F1同姿质量与支承接口原量.json",ent["fixed_pose_context"])
        assert context["pose_key"]=="A/F1/+16mm/W0/51"
        mass,feet=unpack_context(context)
        src=Files()
        helpers=geometry_helpers(src)
        lp=setup(m,kind)
        matrix=lp["Aub"].tocsr()
        lo=np.array([-np.inf if a is None else a for a,b in lp["bounds"]])
        hi=np.array([np.inf if b is None else b for a,b in lp["bounds"]])
        matrix_digest=arrays_out(f"{key}_LP矩阵与格序.npz",c=lp["c"],eq=lp["Aeq"],b=lp["b"],u=lp["bub"],
                 ub_values=matrix.data,ub_columns=matrix.indices,ub_rows=matrix.indptr,ub_shape=matrix.shape,
                 lower=lo,upper=hi,side=m["sides"],local=m["local"],world=m["points"],area=m["area"])
    from scipy.optimize import linprog
    method="highs-ds" if branch=="C" else "highs-ipm"
    deadline=int(os.environ["LIMIT_NS"])
    timeout=min(24.5,(deadline-perf_counter_ns())/1e9-.6)
    if timeout<=0.:raise TimeoutError("entry used the available slot time before solver call")
    authorize(key)
    with reserve("LP",key,method=method,authorization_sha256=AUTH,pose_key=context["pose_key"],
                 model_sha256=matrix_digest,physical_F1_raw_sha256=context["D_F1_raw_sha256"],
                 max_iterations=500,solver_time_limit_s=timeout,deadline_ns=deadline) as ident:
        ans=linprog(lp["c"],A_ub=matrix,b_ub=lp["bub"],A_eq=lp["Aeq"],b_eq=lp["b"],
                    bounds=lp["bounds"],method=method,
                    options=dict(maxiter=500,time_limit=timeout,primal_feasibility_tolerance=1e-9,
                                 dual_feasibility_tolerance=1e-9,ipm_optimality_tolerance=1e-9))
        orig=solver_card(ans)
        digest=write(f"{key}_求解原量.json",orig)
        log("F1_static_raw",key=key,solve_id=ident,evidence=digest,success=orig["success"],status=orig["status"])
        if not ans.success or orig["iterations"]>500 or orig["crossover_iterations"]>500:
            raise ValueError(f"{key} solver did not complete within approved status/iteration limits: {ans.message}")
        verdict=certify(lp,ans.x,mass,feet,helpers)
        verdict.update(key=key,method=method,iterations=orig["iterations"],solve_id=ident,
                       raw_sha256=digest,LP_matrix_sha256=matrix_digest,shared_pose_key=context["pose_key"],
                       frozen_branch_model_sha256=ent["static_assets"][branch])
        out=write(f"{key}_验收.json",verdict)
        print(key,"passed",verdict["passed"],"normal",verdict["normal"],
              "min capacity",min(verdict["axis_capacity_lower_Nm"]),verdict["issues"],flush=True)
        if not verdict["passed"]:
            raise ValueError(f"{key} strict witness did not pass: {verdict['issues']}")
        log("F1_static_pass",key=key,solve_id=ident,evidence=out)


def main():
    ready()
    mode,=sys.argv[1:]
    if mode=="register":return registration()
    if mode in ("C-dry","D-dry","timeout"):return dry(mode)
    if mode=="prepare":return prep()
    if mode in SLOTS:return solve(mode)
    deny("only 51 static work is authorized",mode=mode)

if __name__=="__main__":
    main()
