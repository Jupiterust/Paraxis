"""Construct exact-endpoint curves and diagnose sampled constraints."""
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import linprog

import frozen as F
from frozen import OUT, FULL, PRIOR, W, EPS, old, save, read, system, split, case_id

SCALE=np.array([1.,1.,1.,20.,20.,20.,1.,20.])
NORMALS=np.c_[np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)]
FACET=.45*np.cos(np.pi/8)


def journal(name="求解调用.jsonl"):
    return old.journal(name)


def solve(pack,key,m,method="highs-ipm"):
    used=Counter(v["pack"] for v in journal())
    assert used[pack]<F.LIMITS[pack] and sum(used.values())<48
    item=dict(id=sum(used.values())+1,pack=pack,slot=used[pack]+1,key=key,method=method,
              started=old.now())
    old.write("求解调用.jsonl",item)
    answer=dict(item,status="exception")
    try:
        ans=linprog(m["obj"],A_ub=m["ub"],b_ub=m["u"],A_eq=m["eq"],b_eq=m["b"],bounds=m["bounds"],
                    method=method,options=dict(time_limit=16.,primal_feasibility_tolerance=1e-9,
                                              dual_feasibility_tolerance=1e-9))
        answer.update(status=int(ans.status),message=str(ans.message))
    finally:
        old.write("求解返回.jsonl",dict(answer,ended=old.now()))
    return ans


def wrench_map(s):
    m=s["mat"]
    pts=np.array([p[3] for p in m["points"]])
    x,y,z=pts.T
    rows=np.zeros((3,len(m["obj"])))
    rows[0,1:-1:3],rows[0,2:-1:3]=-z,y
    rows[1,0:-1:3],rows[1,2:-1:3]=z,-x
    rows[2,0:-1:3],rows[2,1:-1:3]=-y,x
    _,t=old.gate.roll_map(s)
    return np.vstack([m["eq"][:3],rows,m["force"][0,0,2],t[0]])[:,:-1]


def rhs(study,s):
    normal,a=split(study,s)
    cm=a["CoM_world_m"]
    av,_=old.gate.roll_map(s)
    result=np.r_[[0.,0.,W],np.cross(cm,[0.,0.,W]),normal[0],s["spring_Roll_Nm"][0]-av[0]]
    return result,normal,a


def grid_from_archives():
    rows=read(OUT/"A_端点与既有内点只读回放.json")
    with ExitStack() as es:
        files={k:es.enter_context(np.load(p,allow_pickle=False)) for k,p in
            dict(prior=PRIOR/"逐材料格坐标有效面积及三向力.npz",C=FULL/"C_063重配原始格力.npz",
                 D=FULL/"D_区间采样原始格力.npz").items()}
        return {(q["i"],q["side"],q["t"]):F.raw(files[q["package"]],q["key"])[0] for q in rows}


def checks(s,f):
    a=s["mat"]
    v=np.r_[f.ravel(),0.]
    tm=-a["motor"]@v-a["gravity"]
    v[-1]=np.max(abs(tm))
    base=old.stage.fast(s,v)
    g=old.hp.direct(s["st"],a,s["ids"],v,s["hw"],"slot_mass",True)
    p=np.array([u[1] for u in a["bounds"][2:-1:3]])
    normal=f[:,2]
    side=s["ids"]//720
    mfac=FACET*normal[:,None]-f[:,:2]@NORMALS.T
    vals=dict(normal_min_N=float(min(normal)),pressure_force_margin_N=float(min(p-normal)),
         friction_force_margin_N=float(min(mfac.ravel())),zero_material_abs_N=float(np.max(abs(f[p==0]),initial=0.)),
         most_negative_normal_grid=int(s["ids"][np.argmin(normal)]),
         thinnest_pressure_grid=int(s["ids"][np.argmin(p-normal)]),
         thinnest_friction_grid=int(s["ids"][np.unravel_index(np.argmin(mfac),mfac.shape)[0]]),
         leg_margin_Nm=11.16-float(max(abs(tm))),leg_Nm=tm,
         active_margin_deg=49-float(np.max(abs(s["st"]["motor_deg"]))),
         theta_margin_deg=10-float(np.max(abs(s["st"]["theta_deg"]-90))),
         max_pitch_Nm=float(np.max(abs(base["tau_physical_RPY_Nm"][:,1]))),
         cop_margin_mm=float(min(x for x in base["CoP_edge_mm"] if x is not None)-5),
         CoP_edge_mm=base["CoP_edge_mm"],E_force_on_CPE_N=base["E_force_on_CPE_N"],
         E_moment_on_CPE_Nm=base["E_moment_on_CPE_Nm"],yaw_reaction_CPE_Nm=-base["tau_physical_RPY_Nm"][:,2],
         roll_error_Nm=s["spring_Roll_Nm"]-base["tau_shared_Nm"][old.gate.ROLL],
         force_error_N=g["checks"]["force_global_error_N"],moment_error_Nm=g["checks"]["moment_global_error_Nm"],
         leg_mapping_error_Nm=g["checks"]["leg_map_error_Nm"],ankle_mapping_error_Nm=g["checks"]["ankle_map_error_Nm"],
         closure_mm=1000*s["st"]["closure_m"],
         wheel_gap_mm=1000*np.min(s["st"]["wheel_gaps"]),sole_gap_mm=1000*s["st"]["pressure_lowest_m"],
         per_foot_force_N=base["foot_force_world_N"])
    vals["point_numerically_passes"]=bool(
         min(vals["normal_min_N"],vals["friction_force_margin_N"],vals["pressure_force_margin_N"])>=-1e-8
         and vals["zero_material_abs_N"]<=1e-8 and vals["cop_margin_mm"]>=-1e-6
         and vals["leg_margin_Nm"]>=-EPS and vals["max_pitch_Nm"]<=16+EPS
         and vals["active_margin_deg"]>=-EPS and vals["theta_margin_deg"]>=-EPS
         and np.max(abs(vals["roll_error_Nm"]))<=EPS
         and vals["force_error_N"]<=1e-5 and vals["moment_error_Nm"]<=1e-6
         and vals["leg_mapping_error_Nm"]<=1e-6 and vals["ankle_mapping_error_Nm"]<=1e-6)
    return vals


def new_anchor(study,i,side,t,start,end,pack=None,method="highs-ipm"):
    s=system(study,i,side,t)
    _,force,_=rhs(study,s)
    assert min(force)>0
    row=dict(exact_Fz_LR_N=force,exact_unloading_N=force[int(side=="L")])
    m=F.source.C.prior_contact.split_model(s,row,True)
    reference=(1-t)*start+t*end
    objective=old.u.proximity(m,s["ids"],reference,weight_motor=.001)
    r=solve(pack or ("B" if i==0 else "C"),f"{case_id(i,side)}/{t:.9f}",objective,method)
    if not r.success:
        return None,dict(status=int(r.status),message=str(r.message))
    out=r.x[:len(m["obj"])-1].reshape(-1,3)
    return out,checks(s,out)


def route(matrix,mid,cap):
    z=mid[:,2]
    cone=np.min(FACET*z[:,None]-mid[:,:2]@NORMALS.T,axis=1)
    slack=np.minimum.reduce([z,cap-z,cone])
    selected=slack>1e-7
    assert np.count_nonzero(selected)>=8
    # A constant right inverse, distributed across cells with positive midpoint slack.
    # The 8x8 scaled Gram matrix and its residual are archived.
    a=SCALE[:,None]*matrix
    weights=np.repeat(np.where(selected,slack**2,0.),3)
    weighted=weights[:,None]*a.T
    gram=a@weighted
    cond=float(np.linalg.cond(gram))
    assert cond<1.e10
    inverse=np.linalg.solve(gram,weighted.T).T*SCALE
    identity=matrix@inverse
    assert np.max(abs(identity-np.eye(8)))<1e-8
    return inverse,dict(selected_cells=np.flatnonzero(selected),condition_number=cond,
                        binary64_identity_residual=float(np.max(abs(identity-np.eye(8)))))


def evaluate_coeff(s, coeff, t):
    """Original archived endpoints returned byte-for-byte. Shared real limits use the same vectors."""
    knots,forces,targets,routes=coeff
    hit=np.flatnonzero(knots==t)
    if hit.size:
        return forces[hit[0]].copy(), np.zeros(8)
    j=int(np.searchsorted(knots,t))-1
    u=(t-knots[j])/(knots[j+1]-knots[j])
    # Endpoint-derived offset makes the correction vanish at both boundary knots.
    actual_target=s
    gap=actual_target-((1-u)*targets[j]+u*targets[j+1])
    result=(1-u)*forces[j]+u*forces[j+1]+(routes[j]@gap).reshape(-1,3)
    return result,gap


def coeffs(study,i,side,archive):
    s0=system(study,i,side,0.)
    matrix=wrench_map(s0)
    cap=np.array([u[1] for u in s0["mat"]["bounds"][2:-1:3]])
    # For the single-stance endpoint the weak cells are retained, with zero bounds there.
    # All case starts are double-support and determine per-cell material limits.
    ts=sorted(t for x,d,t in archive if (x,d)==(i,side))
    fs=np.array([archive[i,side,t] for t in ts])
    targets=[]
    records=[]
    for t in ts:
        s=system(study,i,side,t)
        assert np.max(abs(wrench_map(s)-matrix))<1e-12
        targets.append(rhs(study,s)[0])
    matrices=[]
    for j in range(len(ts)-1):
        k,detail=route(matrix,(fs[j]+fs[j+1])/2,cap)
        matrices.append(k)
        records.append(dict(t0=ts[j],t1=ts[j+1],**detail))
    return (np.array(ts),fs,np.array(targets),np.array(matrices)),matrix,cap,records


def main():
    assert not journal()
    study=F.source.C.study_from_source()
    arc=grid_from_archives()
    new=[]
    for i,side in F.CASES:
        # 7 uniform start interior anchors per side. End section already has 9 replays;
        # add one early and one near zero per side, retaining all archived vectors.
        times=np.arange(1,8)/8 if i==0 else (.0625,255/256)
        for t in times:
            sample,q=new_anchor(study,i,side,float(t),arc[i,side,0.],arc[i,side,1.])
            if sample is not None and q["point_numerically_passes"]:
                arc[i,side,float(t)]=sample
            new.append(dict(i=i,side=side,t=t,stored=(i,side,float(t)) in arc,result=q))
        print("anchors",i,side,sum(v["stored"] for v in new if (v["i"],v["side"])==(i,side)),flush=True)
    save("BC_新增锚点验收.json",new)
    data={}
    config={}
    for i,side in F.CASES:
        key=case_id(i,side)
        bundle,m,cap,routes=coeffs(study,i,side,arc)
        for suffix,d in zip(("times","anchors","targets","router"),bundle):
            data[key+"_"+suffix]=d
        data[key+"_world_matrix"]=m
        data[key+"_capacity_N"]=cap
        data[key+"_material_id"]=system(study,i,side,0.)["ids"]
        config[key]=routes
    np.savez_compressed(OUT/"BC_连续纠偏系数及端点原始格力.npz",**data)
    save("BC_连续曲线路由条件.json",config)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
