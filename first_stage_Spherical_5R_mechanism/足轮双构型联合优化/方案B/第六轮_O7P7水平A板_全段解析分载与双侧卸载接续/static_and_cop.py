"""Signed B/C packages. Each actual LP is counted before invocation."""
from collections import Counter
import json
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

import analytic_full as A
from analytic_full import OUT, W, EPS, LIMITS, START, PRIOR, old, read, save

sys.path.insert(0,str(PRIOR))
import contact_witness as prior_contact


def journal(name="调用.jsonl"):
    return old.journal(name)


def log_lp(pack, frame, label, model, method="highs-ipm"):
    calls=journal()
    used=sum(e["pack"]==pack for e in calls)
    assert used<LIMITS[pack] and len(calls)<160 and START+len(calls)<24000
    call=dict(id=len(calls)+1, pack=pack, pack_call=used+1, frame_id=frame, label=label,
              method=method, started=A.prior.now())
    old.write("调用.jsonl",call)
    record=dict(call,status="exception")
    try:
        r=linprog(model["obj"],A_ub=model["ub"],b_ub=model["u"],A_eq=model["eq"],b_eq=model["b"],
                  bounds=model["bounds"],method=method,options=dict(time_limit=16.,
                    primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        record.update(status=int(r.status), message=r.message)
    finally:
        old.write("返回.jsonl",dict(record,ended=A.prior.now()))
    return r


def row_for(frame):
    return dict(frame,exact_two_positive=True,dual_positive=True,interval_L_N=frame["left_necessary_interval_N"])


def store_book(study, name):
    arrays={}
    idx={}
    for key, value in study.witnesses.items():
        idx[key]=dict(frame_id=value["frame_id"],tag=value["tag"])
        for suffix,k in (("_points_world_m","positions"),("_force_world_N","forces"),("_grid_global_0based","grid_global_0_based")):
            arrays[key+suffix]=value[k]
    pts, area=study.board
    arrays["cell_center_E_mm_each_foot"]=pts*1000
    arrays["cell_effective_area_mm2_each_foot"]=area*1e6
    np.savez_compressed(OUT/(name+".npz"),**arrays)
    save(name+"_索引.json",idx)


def study_from_source():
    return old.Study(read(old.PATH)["proof"]["rows"][:65],read(old.EX)["paths"]["L"]["selected"][:65])


def B(study, data):
    result=[]
    nodes=([62]+[i for i in range(1,64) if i!=62 and i not in A.ARCHIVED])
    assert len(nodes)==58
    for i in nodes:
        for side in "LR":
            a=row_for(data[i,side])
            s=study.frame(i,side)
            key=s["key"]
            r=log_lp("B",key,"exact_analytic_load",prior_contact.split_model(s,a,True))
            record=dict(i=i,side=side,frame_id=key,status="未决",lp_status=int(r.status),message=r.message,
                        proof_scope="固定解析分载", exact_unloading_N=a["exact_unloading_N"], acceptance=None)
            if r.success:
                try:
                    record["acceptance"]=prior_contact.independent_check(study,s,a,r,True,"B")
                    record["status"]="通过"
                except AssertionError as err:
                    study.witnesses.pop(f"{i:03d}_{side}_B",None)
                    record["validation"]=str(err)
            result.append(record)
            old.write("B_逐帧进度.jsonl",record)
            if i in (62,15,31,47,61):
                print("B",i,side,record["status"],flush=True)
    save("B_补查逐帧同解.json",result)
    replay={ (r["i"],r["side"]):r for r in read(OUT/"A_既有配载见证只读回放.json")
             if r["pressure_vector_key"].endswith(("A_replay","IPM"))}
    indexed={(r["i"],r["side"]):r for r in result}
    state=[]
    for side in "LR":
        previous=None
        for i in range(65):
            q=indexed.get((i,side))
            w=replay.get((i,side)) if q is None else q["acceptance"]
            load=w["checked_world_force_N"][int(side=="L")][2] if w else None
            delta=load-previous if load is not None and previous is not None else None
            state.append(dict(i=i,side=side,frame_id=data[i,side]["frame_id"],
                 status=q["status"] if q else "通过",source="新求解" if q else "历史回放",
                 actual_unloading_N=load,delta_unloading_N=delta,exact_unloading_N=data[i,side]["unloading_for_sequence_N"],
                 key=w["pressure_vector_key"] if w else None,leg_margin_Nm=w["leg_margin_Nm"] if w else None,
                 Pitch_reserve_Nm=w["Pitch_reserve_Nm"] if w else None,CoP_reserve_mm=w["CoP_reserve_mm"] if w else None,
                 pressure_peak_kPa=w["pressure_peak_kPa"] if w else None,friction_facet_fraction=w["friction_facet_fraction"] if w else None,
                 active_reserve_deg=w["active_reserve_deg"] if w else None,theta_margin_deg=w["theta_margin_deg"] if w else None,
                 max_Roll_error_Nm=w["Roll_max_error_Nm"] if w else None))
            previous=load
    save("B_全部节点状态.json",state)
    A.table("B_双侧65帧验收矩阵.csv",state)
    store_book(study,"B_新增节点原始材料格力")
    return state


def max_cop_model(s,row,weak):
    model=prior_contact.split_model(s,row,True)
    c=len(model["obj"])
    pivot=s["st"]["stance"][weak]
    rot=s["st"]["orientation"][weak]
    edge_rows=np.zeros((4,c+1))
    distances=np.zeros((len(s["mat"]["points"]),4))
    for j,(side,_,_,point,_) in enumerate(s["mat"]["points"]):
        if side!=weak:
            continue
        x,y,_=(point-pivot)@rot
        distances[j]=1000*np.array([.03-x,x+.15,.05-y,y+.05])
        edge_rows[:,3*j+2]=5-distances[j]
    fz=row["exact_Fz_LR_N"][weak]
    # Distances in mm, the last variable is the added CoP clearance in mm.
    edge_rows[:,-1]=fz
    m=dict(eq=sparse.hstack([model["eq"],sparse.csr_matrix((len(model["b"]),1))],format="csr"),b=model["b"],
           ub=sparse.vstack([sparse.hstack([model["ub"],sparse.csr_matrix((len(model["u"]),1))]),edge_rows],format="csr"),
           u=np.r_[model["u"],np.zeros(4)],obj=np.r_[np.zeros(c),-1.],bounds=model["bounds"]+[(0.,None)])
    return m,distances


def C(study, data):
    certificates=[]
    for side in "RL":
        weak=int(side=="L")
        row=row_for(data[63,side])
        s=study.frame(63,side)
        model,distances=max_cop_model(s,row,weak)
        for method,tag in (("highs-ipm","CI"),("highs-ds","CD")):
            r=log_lp("C",s["key"],"maximum_weak_CoP",model,method)
            record=dict(frame_id=s["key"],side=side,physical_weak_foot="LR"[weak],solver_status=int(r.status),tag=tag)
            if r.success:
                from types import SimpleNamespace
                proof=prior_contact.independent_check(study,s,row,SimpleNamespace(x=r.x[:-1]),True,tag)
                force=r.x[:-2].reshape(-1,3)
                fz=row["exact_Fz_LR_N"][weak]
                edges=force[:,2] @ distances / fz
                primal=float(r.x[-1])
                lo,hi=r.lower.marginals,r.upper.marginals
                lam,mu=r.eqlin.marginals,r.ineqlin.marginals
                dual=lam@model["b"]+mu@model["u"]
                dual+=sum(v*a for v,(a,_) in zip(lo,model["bounds"]) if a is not None)
                dual+=sum(v*b for v,(_,b) in zip(hi,model["bounds"]) if b is not None)
                station=np.max(abs(model["eq"].T@lam+model["ub"].T@mu+lo+hi-model["obj"]))
                dual_sign=max(0.,max(mu),-min(lo),max(hi))
                assert abs(primal+dual)<1e-6 and station<1e-7 and dual_sign<1e-8
                assert abs(min(edges)-5-primal)<1e-6
                record.update(primal_m_mm=primal,achieved_lower_mm=float(min(edges)-5),dual_upper_mm=-float(dual),
                       original_margin_mm=next(q for q in read(PRIOR/"完整配载与独立验收.json") if q["i"]==63 and q["side"]==side)["primary"]["CoP_edges_mm"][weak]-5,
                       edge_distances_mm=edges,controlling_edges=np.asarray(["前缘","后缘","+Y边","−Y边"])[abs(edges-min(edges))<1e-6].tolist(),
                       case=proof,dual_stationarity=station,dual_sign_violation=dual_sign,
                       dual_equality=lam,dual_inequality=mu,dual_bound_lower=lo,dual_bound_upper=hi)
            certificates.append(record)
            save("C_063弱载足最大CoP与独立证书.json",certificates)
            print("C",side,tag,record.get("primal_m_mm"),flush=True)
    store_book(study,"C_063重配原始格力")


def main():
    gate=read(OUT/"A_解析关口与调用总账.json")
    assert gate["gate_pass"] and not journal()
    for name,digest in read(OUT/"A_冻结输入与版本指纹.json")["files"].items():
        assert A.sha(A.Path(name))==digest,name
    data={(r["i"],r["side"]):r for r in read(OUT/"A_逐侧全段解析与顺序原始证据.json")}
    study=study_from_source()
    B(study,data)
    study.witnesses.clear()
    C(study,data)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
