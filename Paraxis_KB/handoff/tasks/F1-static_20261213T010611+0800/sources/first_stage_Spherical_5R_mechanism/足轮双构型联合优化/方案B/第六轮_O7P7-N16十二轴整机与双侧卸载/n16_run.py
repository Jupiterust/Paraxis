"""Approved A through D solve sequence. All invocations are recorded before dispatch."""
from collections import Counter
from functools import lru_cache
from datetime import datetime, timezone, timedelta
import csv, hashlib, json, math
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation
import n16_model as m

OUT=m.OUT
PRIOR=12018
UPPER=dict(A=(48,24,24),B=(0,112,112),C=(0,96,96),D=(8,28,28))
SIDE={s:i for i,s in enumerate("CLR")}
def append(name,data):
    import os
    with (OUT/name).open("a",encoding="utf8") as f:
        f.write(json.dumps(data,ensure_ascii=False,default=m.val,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
def ledger(file):
    p=OUT/file
    return [json.loads(line) for line in p.read_text(encoding="utf8").splitlines()] if p.exists() else []
def call(pack,side,key,solver_name,fn,*args,**kwargs):
    records=ledger("调用_新增求解.jsonl")
    pos=1+sum(z["pack"]==pack and z["side"]==side for z in records)
    assert pos<=UPPER[pack][SIDE[side]] and len(records)<576
    n=len(records)+1
    stamp=dict(id=n,pack=pack,side=side,subcall=pos,method=solver_name,key=key,
               timestamp=datetime.now(timezone(timedelta(hours=8))).isoformat())
    append("调用_新增求解.jsonl",stamp)
    result=None
    try:
        print("solve",n,pack,side,key,flush=True)
        result=fn(*args,**kwargs)
        if result.x is not None:
            np.savez_compressed(OUT/f"解向量/{n:03d}.npz",x=result.x)
        return result,n
    finally:
        append("调用返回.jsonl",dict(stamp,status=None if result is None else int(result.status),
            message="exception" if result is None else str(result.message),
            iterations=None if result is None else getattr(result,"nit",None),
            solution=None if result is None or result.x is None else f"解向量/{n:03d}.npz"))

def lp(p,pack,side,key,method="highs-ipm",ref=None,min_slack=None):
    N=len(p["obj"])
    obj,eq,ub,rhs,bounds=p["obj"],p["eq"],p["ub"],p["u"],p["bounds"]
    if ref is not None:
        # Same optimal normalized torque-margin tier; pick the closest grid to the prior witness.
        a=N-1
        lo=np.asarray(ref).ravel()
        id0=np.arange(a)
        eye=sparse.eye(a,format="csr")
        I=sparse.hstack((eye,sparse.csr_matrix((a,1))),format="csr")
        ub=sparse.vstack((sparse.hstack((ub,sparse.csr_matrix((ub.shape[0],a)))),sparse.hstack((I,-eye)),
                          sparse.hstack((-I,-eye))),format="csr")
        rhs=np.r_[rhs,lo,-lo]
        eq=sparse.hstack((eq,sparse.csr_matrix((eq.shape[0],a))))
        obj=np.r_[np.zeros(N),np.ones(a)]
        bounds=bounds[:-1]+[(max(min_slack-1.e-7,0.),1.)]+[(0.,None)]*a
    return call(pack,side,key,method,linprog,obj,A_ub=ub,b_ub=rhs,A_eq=eq,b_eq=p["b"],bounds=bounds,
                method=method,options=dict(time_limit=40.,primal_feasibility_tolerance=1e-9,
                                            dual_feasibility_tolerance=1e-9))

def tkey(i):
    return "%06.2f"%i if i!=int(i) else f"{int(i):03d}"
def correction(pose,anchor):
    xyz=np.array([0,1,5])
    rot=Rotation.from_euler("xyz",pose[2:5]*[1,-1,1])
    ref=Rotation.from_euler("xyz",anchor[2:5]*[1,-1,1])
    return np.r_[(pose-anchor)[xyz]*1000,np.rad2deg((rot*ref.inv()).as_rotvec())]
def shifted(anchor,delta):
    out=anchor.copy()
    out[[0,1,5]]+=np.asarray(delta[:3])*.003
    R=Rotation.from_euler("xyz",anchor[2:5]*[1,-1,1])
    out[2:5]=(Rotation.from_rotvec(np.asarray(delta[3:])*np.deg2rad(.25))*R).as_euler("xyz")*[1,-1,1]
    return out
def key_state(ctx,sd,i,pose=None):
    if i==450:
        return m.state(ctx,sd,0,wheel=True)
    if i==int(i):
        return m.state(ctx,sd,int(i),pose)
    floor=int(i);a,b=(ctx[3][k] for k in (floor,floor+1))
    A,B=np.array(a["pose"]),np.array(b["pose"])
    w=i-floor
    x=(1-w)*A+w*B
    R1,R2=(Rotation.from_euler("xyz",v[2:5]*[1,-1,1]) for v in (A,B))
    x[2:5]=(Rotation.from_rotvec(w*(R2*R1.inv()).as_rotvec())*R1).as_euler("xyz")*[1,-1,1]
    x*= [1,-1,-1,1,-1,1] if sd=="R" else np.ones(6)
    h=(1-w)*a["lift_m"]+w*b["lift_m"]
    return m.hp.u.state(ctx[0],ctx[1],sd,x if pose is None else pose,h),h,x

def check_geometry(st,h,side,fc,i):
    if st is None:return "闭环"
    if i!=450 and (why:=m.hp.u.geom(st,side,h)):return why
    if max(abs(st["motor_deg"]))>49.+1e-7:return "腿轴49°"
    if np.max(abs(st["theta_deg"]-90.))>10.+1e-7:return "腿部θ窗口"
    if np.max(abs(st["angles"][:,2]))>np.deg2rad(.05):return "Yaw锁定"
    if (np.rad2deg(np.abs(st["angles"][:,:2]))>[30.+1.e-7,110.+1.e-7]).any():return "足式名义行程"
    if i!=450 and np.max(abs(st["orientation"][:,:,2]-[0,0,1]))>=1e-8:return "足板法向"
    for f in fc:
        if f["k"]["stop"]:return f["k"]["stop"]
        rr=f["resolution"]
        if rr["rod_m"]>1.e-6 or min(rr["min_B"],rr["min_A"])<=1.e-11 or rr["power_W"]>1.e-8:
            return "N16分支或虚功验收"
        sp=f.get("space")
        if sp and (sp["hits"] or (sp["min_side_mm"] is not None and sp["min_side_mm"]<=0)):
            return "N16具名代理空间见证"
        if i==0 and sp and not sp["fully_crossed"]:return "E0跨轮判据"
    return None

def old_normal(ctx,i):
    if i>=64:return 0.
    if i==int(i):
        return ctx[3][int(i)]["foot_load_N"][1][2]
    a,b=ctx[3][int(i):int(i)+2]
    return np.interp(i,[int(i),int(i)+1],[a["foot_load_N"][1][2],b["foot_load_N"][1][2]])

def problem(ctx,sd,i,pose=None,normal=None,transfer=0,cap=10.,space=True):
    st,h,anchor=key_state(ctx,sd,i,pose)
    feet=m.foot_geometry(st,ctx[-1],space) if st is not None else []
    p=None
    reason=check_geometry(st,h,sd,feet,i)
    x=anchor if pose is None else pose
    if reason is None:
        weak=1-int(sd=="R") if 64<=i<450 else None
        mode=("WA","WA") if i==450 else (("E","") if sd=="L" else ("","E")) if h>0. else ("E","E")
        left=73.575 if i==0 else None if normal is None or i>=64 else (147.15-normal if sd=="L" else normal)
        p=m.prepare(st,ctx,feet,mode,weak,left,transfer=transfer,caps=np.r_[[11.16]*8,[cap]*4])
    return p,reason,x,anchor,h

def geometry_summary(p):
    st=p["st"]
    return dict(theta=st["theta_deg"],feet=[dict(q=f["q"],angle=f["angle_deg"],
                    spatial=f.get("space"),resolution=f["resolution"]) for f in p["feet"]],
                foot_R=st["orientation"],foot_xy_m=st["stance"][:,:2],
                lower_sine=m.hp.u.s.phase_margin(st)[0],spherical_smin=m.hp.u.s.phase_margin(st)[1])

def do(ctx,pack,sd,i,method="highs-ipm", pose=None,normal=None,reference=None,transfer=0,cap=10.,tag=""):
    directory=OUT/"逐帧"
    token=f"{pack}_{sd}_{tkey(i)}{tag}"
    p,issue,x0,anchor,h=problem(ctx,"L" if sd=="C" else sd,i,pose,normal,transfer,cap)
    row=dict(pack=pack,side=sd,frame=i,token=token,pose=x0,anchor=anchor,lift_m=h,
            offset=None if anchor is None else correction(x0,anchor),issue=issue,
            normal_target=normal,transfer=transfer,cap=cap,passed=False,calls=[])
    if issue is None:
        solution,n=lp(p,pack,sd,token,method)
        row["calls"]=[n]
        row["status"]=int(solution.status)
        row["message"]=solution.message
        if solution.success:
            sol=solution.x
            if reference is not None:
                ref=reference[p["cell"]].copy()
                ref[p["cell"]<0]=0.
                res,n=lp(p,pack,sd,token+"_接续格力",method,ref,sol[-1])
                row["calls"].append(n)
                if res.success:sol=res.x[:len(p["obj"])]
            check=m.evaluate(p,sol)
            row["passed"]=check["pass_"]
            row["metrics"]=check
            row["geometry"]=geometry_summary(p)
            row["min_normalized_torque_margin"]=sol[-1]
            row["cg_m"]=p["mass"][1]["CG_m"]
            row["joint_gravity"]=p["gravity1"]
            append("同姿变化摘要.jsonl",dict(token=token,delta_float_grav=p["mass"][1]["gravity_world_origin"]-p["mass"][0]["gravity_world_origin"],
                                           delta_tau_from_gravity=p["gravity0"]-p["gravity1"]))
            if p["mode"]==("WA","WA"):
                row["points_N"]=sol[:-1].reshape(-1,3)
    m.save(f"逐帧/{token}.json",row)
    append("逐帧索引.jsonl",{k:v for k,v in row.items() if k not in ("metrics","geometry","points_N")})
    return row
def inputs():
    a=m.read(OUT/"A0_签批附录34项指纹.json")
    dep=m.read(OUT/"A0_传递依赖指纹.json")
    assert len(a["appendix"])==34 and all(r["match"] for r in a["appendix"]) and all(x["match"] for x in dep)
    def sha(p):
        return hashlib.sha256(Path(p).read_bytes()).hexdigest().upper()
    assert sha(a["task"])==a["sha256"]=="875CFC1A48466E805111930465B9AC30D41C57E58F36B1CAFBDD448EB928E1CE"
    sign=Path(a["task"].replace("_正式执行任务书_v1.0_待三方签批.md","_v1.0_三方签批记录.md"))
    assert a["sha256"] in sign.read_text(encoding="utf-8-sig") and "项目负责人、分析 Agent 1、分析 Agent 2 同意同一版本" in sign.read_text(encoding="utf-8-sig")
    for p in a["appendix"]:assert sha(p["path"])==p["expected"],p["path"]
    for p in dep:assert sha(p["path"])==p["fingerprint"],p["path"]
    files={int(row["id"]):Path(row["path"]) for row in a["appendix"]}
    assert (OUT/"A0_两层原始回归与新质量固定格力诊断.json").is_file()
    (OUT/"解向量").mkdir(exist_ok=True)
    (OUT/"逐帧").mkdir(exist_ok=True)
    m.save("执行版本.json",dict(task=a["task"],task_sha256=a["sha256"],sign=str(sign),signature_sha256=sha(sign),
           files={p.name:sha(p) for p in OUT.glob("*.py")},prior=PRIOR,
           addon_source_set=len(dep),appendix_count=len(files),budget=UPPER,
           leg_axis_cap_deg=49.,N16="真实物理外向与E0，止挡待证",
           tolerances="签批表；保留旧矩阵行缩放，高级目标为最大化十二轴最小相对力矩余量"))
    return files,m.configuration(files)

def archived_A_e0():
    return m.read(OUT/"A0_两层原始回归与新质量固定格力诊断.json")

def same_frame(ctx,i,sd,old_grids,entry):
    p,reason,_,_,_=problem(ctx,sd,i,space=False)
    assert reason is None
    if i==450:
        f0=np.r_[np.asarray(old_grids).ravel(),0.]
        f1=np.r_[np.asarray(entry["points_N"]).ravel(),0.]
    else:
        f0=np.r_[np.asarray(old_grids)[p["cell"]].ravel(),0.]
        f1=np.r_[np.asarray(entry["metrics"]["slot_contact_force"])[p["cell"]].ravel(),0.]
    old=-p["gravity0"]-p["matrix"]@f0
    fixed=-p["gravity1"]-p["matrix"]@f0
    new=-p["gravity1"]-p["matrix"]@f1
    dG=p["gravity0"]-p["gravity1"]
    dC=-p["matrix"]@(f1-f0)
    m.save(f"同帧归因_{sd}_{i}.json",dict(frame=i,side=sd,axes=m.NAMES,old_expressed_in_N16=old,
           new_mass_old_grid=fixed,new_mass_new_grid=new,delta_gravity=dG,delta_contact=dC,
           closure_residual=new-old-dG-dC,old_fixed_floating=m.evaluate(p,f0)["floating"],
           new_cg=p["mass"][1]["CG_m"],old_cg=p["mass"][0]["CG_m"],old_and_new_first_kgm=[a["first_kgm"] for a in p["mass"]],
           N16_ankle_grav_generalized=[f["g_Q"] for f in p["feet"]],
           AA2_coordinates="原槽质量历史轴矩另表，两足曲柄差值在N16坐标中归因"))

def run_A(ctx):
    old=archived_A_e0()
    e=do(ctx,"A","C",0,reference=np.asarray(old["old"][0]["force"]))
    if not e["passed"]:
        return None
    e0=np.asarray(e["metrics"]["force_world_by_contact_role"])[:,0,2]
    if np.max(abs(e0-73.575))>1e-5:
        return None
    same_frame(ctx,0,"L",old["old"][0]["force"],e)
    wheel=do(ctx,"A","C",450)
    if wheel["passed"]:same_frame(ctx,450,"L",old["old"][-1]["force"],wheel)
    endpoints={}
    for sd in "LR":
        row=do(ctx,"A",sd,64)
        endpoints[sd]=row["passed"]
        if row["passed"]:
            grid=np.array(old["old"][1]["force"]).reshape(2,720,3)
            if sd=="R":
                loc=m.hp.CELLDATA["HPT_slot32"][0]
                mirror=np.array([np.argmin(np.linalg.norm(loc-x*m.MIRROR.diagonal(),axis=1)) for x in loc])
                grid=(grid[::-1][:,mirror]@m.MIRROR)
            same_frame(ctx,64,sd,grid.reshape(1440,3),row)
    m.save("A_放行.json",dict(E0=e["token"],wheel=wheel["passed"],endpoints=endpoints,common_E0_share_N=e0))
    return e

if __name__=="__main__":
    import sys
    files,ctx=inputs()
    operation=sys.argv[1]
    if operation=="A":
        assert not ledger("调用_新增求解.jsonl"),"A 已隔离，源调用账保留"
        run_A(ctx)
