"""Finite continuation probes in the archived local midpoint pose convention."""
from types import SimpleNamespace
from collections import Counter

import numpy as np

import analytic_full as A
import static_and_cop as C
from analytic_full import OUT, PRIOR, W, EPS, old, read, save


def grid(data,key):
    return data[key+"_force_world_N"],data[key+"_grid_global_0based"]


def interpolate_system(study,i,t,side,source):
    if i not in range(64) or not 0.<t<1.:
        raise ValueError("interior pose only")
    a,b=study.raw[i:i+2]
    body=(1-t)*np.asarray(a["pose"])+t*np.asarray(b["pose"])
    force=(1-t)*np.asarray(a["foot_load_N"])+t*np.asarray(b["foot_load_N"])
    if side=="R":
        body=body*old.m.BODY
        force=force[::-1]@old.S
    st=old.u.state(study.cfg,study.bd,side,body,0.)
    issue=old.u.geom(st,side,0.)
    if issue:
        raise ValueError(issue)
    assert np.max(abs(st["theta_deg"]-90))<=10+EPS
    assert abs(st["closure_m"])<=old.u.VOLUMES["position_m"]
    assert np.max(abs(st["pressure_lowest_m"]))<1e-7 and min(st["wheel_gaps"].ravel())>old.u.VOLUMES["position_m"]
    assert np.max(abs(np.asarray(st["orientation"])[:,:,2]-[0,0,1]))<1e-8
    ph=dict(side=side,index=i+1,zero=False,lift_m=0.,foot_load_N=force)
    mat,ids,hw,h,_,desired=old.hp.pressure_model(st,ph,"slot_mass",study.bd,study.spec)
    frame=f'{source["frame_id"]}/to-{i+1:03d}@{t:.9f}'
    s=old.gate.candidate(dict(key=frame,i=i,side=side,st=st,mat=mat,ids=ids,hw=hw,h=h,desired=desired,stop=None,
                      a=-mat["q"][old.stage.INDEX]*old.stage.SIGNS,T=-mat["qF"][old.stage.INDEX]*old.stage.SIGNS[:,None]))
    s["spring_q_rad"]=st["angles"][:,0]*old.SIDEKIT
    s["spring_Roll_Nm"]=old.BP-old.KP*s["spring_q_rad"]
    return body,s


def at_probe(study,i,t,side,source,first,last,endpoints):
    _,left=interpolate_system(study,i,t,"L",source)
    body,s=(left["st"].get("body"),left) if side=="L" else interpolate_system(study,i,t,"R",source)
    if side=="L":
        body=(1-t)*np.asarray(study.raw[i]["pose"])+t*np.asarray(study.raw[i+1]["pose"])
    else:
        err=old.m.verify_mapping(left,s)
        assert max(err["geometry_max_mm"],err["CoM_max_mm"])<1e-6
        assert max(err["rigid_max_reflect_error"],err["axes_world_error"])<1e-8
    s["key"]=f'{source["frame_id"]}/to-{i+1:03d}@{t:.9f}'
    analytic=study.analytic(s)
    y=s["st"]["base"][:,0,1]
    d=y[0]-y[1]
    const=analytic["gravity_Roll_difference_Nm"]+W*(y[1]-analytic["actual_total_CoM_y_m"])
    target=analytic["elastic_mirror_L_minus_R_Nm"]
    nl=(target-const)/d
    weak=int(side=="L")
    amount=(W-nl) if weak else nl
    row=dict(i=i,side=side,exact_Fz_LR_N=[nl,W-nl],D_m=d,constant_Nm=const,delta_tau_Nm=target,
             exact_two_positive=True,dual_positive=True,interval_L_N=[nl-2*EPS/abs(d),nl+2*EPS/abs(d)],
             exact_unloading_N=amount)
    bound=[first["actual_unloading_N"],last["actual_unloading_N"]]
    result=dict(interval_start=i,i_end=i+1,t=t,side=side,sample_id=s["key"],body_m_rad=body,
        shared_node_witness_keys=endpoints,CoM_world_m=s["hw"]["CoM_world_m"],D_m=d,closure_mm=1000*s["st"]["closure_m"],
        analytic_Fz_LR_N=row["exact_Fz_LR_N"],
        exact_unloading_N=amount,within_adjacent_unload=bool(bound[1]<amount<bound[0]),status="未决")
    if not 0.<nl<W:
        result.update(reason="双足正载解析域未通过")
        return result
    model=C.prior_contact.split_model(s,row,True)
    f0,ids0=first["forces"],first["ids"]
    f1,ids1=last["forces"],last["ids"]
    assert np.array_equal(ids0,s["ids"]) and np.array_equal(ids1,s["ids"])
    ref=(1-t)*f0+t*f1
    x0=np.r_[ref.ravel(), min(11.16,np.max(abs(model["motor"]@np.r_[ref.ravel(),0.]+model["gravity"])))]
    result.update(unprojected_force_blend_eq_max=float(np.max(abs(model["eq"]@x0-model["b"]))),
                  unprojected_roll_residual_Nm=s["spring_Roll_Nm"]-(old.gate.roll_map(s)[0]+old.gate.roll_map(s)[1]@x0))
    # The archived midpoint convention rebuilds pose and loads at t.
    # Project the linearly blended grid onto complete same-pose constraints.
    dense=np.zeros((2*old.N,3))
    dense[s["ids"]]=ref
    projected=old.u.proximity(model,s["ids"],dense,weight_motor=.001)
    r=C.log_lp("D",s["key"],"same_grid_projection_near_two_endpoint_interpolant",projected)
    result.update(solver_status=int(r.status),message=r.message)
    if not r.success:
        result.update(reason="单次定姿求解未通过")
        return result
    vx=r.x[:len(model["obj"])]
    tag=f'D_{i:03d}_{t:.9f}'
    q=C.prior_contact.independent_check(study,s,row,SimpleNamespace(x=vx),True,tag)
    result.update(status="通过",acceptance=q,
        max_cell_projection_delta_N=float(np.max(abs(vx[:-1].reshape(-1,3)-ref))),
        weak_max_abs_xyz_each_N=np.max(abs(vx[:-1].reshape(-1,3)[s["ids"]//old.N==weak]),axis=0),
        min_wheel_gap_mm=1000*np.min(s["st"]["wheel_gaps"]),
        weak_sole_gap_mm=1000*s["st"]["pressure_lowest_m"][weak],
        weak_CoP_actual_edge_mm=q["CoP_edges_mm"][weak])
    return result


def node_source():
    current=read(OUT/"B_全部节点状态.json")
    alternate={}
    for r in read(OUT/"C_063弱载足最大CoP与独立证书.json"):
        if r["tag"]=="CI" and r["solver_status"]==0:
            alternate[r["side"]]=r
    return current,alternate


def D(study):
    idx={(r["side"],r["i"]):r for r in read(OUT/"A_逐侧全段解析与顺序原始证据.json")}
    current,alternate=node_source()
    nodes={}
    with (np.load(PRIOR/"逐材料格坐标有效面积及三向力.npz") as reuse,
          np.load(OUT/"B_新增节点原始材料格力.npz") as new,
          np.load(OUT/"C_063重配原始格力.npz") as changed):
        for row in current:
            side,i=row["side"],row["i"]
            option=alternate.get(side) if i==63 else None
            chosen=option["case"]["pressure_vector_key"] if option else row["key"]
            arrays=changed if option else (reuse if row["source"]=="历史回放" else new)
            if chosen:
                f,g=grid(arrays,chosen)
                actual=float(f[g//old.N==int(side=="L"),2].sum())
                if i==64:
                    assert np.max(abs(f[g//old.N==int(side=="L")]))<1e-8
                    actual=0.
                nodes[side,i]=dict(forces=f,ids=g,key=chosen,original_key=row["key"],actual_unloading_N=actual)
    assert np.array_equal(nodes["L",0]["forces"],nodes["R",0]["forces"])
    result=[]
    all_edges=[]
    # Sixteen planned probes per direction, plus two on 061→062, exactly 36 at full coverage.
    fractions={62:(.125,.25,.375,.5,.625,.75,.875),
               63:(.125,.25,.5,.75,.875,.9375,.96875,.984375,.9921875),
               61:(.25,.75)}
    for i in (62,63,61):
        for t in fractions[i]:
            for side in "LR":
                if (side,i) not in nodes or (side,i+1) not in nodes:
                    continue
                first,last=nodes[side,i],nodes[side,i+1]
                endpoints=[first["key"],last["key"]]
                try:
                    r=at_probe(study,i,t,side,idx[side,i],first,last,endpoints)
                except (AssertionError,ValueError) as err:
                    r=dict(interval_start=i,i_end=i+1,t=t,side=side,reason=str(err),status="未决",shared_node_witness_keys=endpoints)
                result.append(r)
                old.write("D_区间实时记录.jsonl",r)
        print("D",i,len(result),dict(Counter(x["status"] for x in result)),flush=True)
    for side in "LR":
        for i in range(64):
            a,b=nodes.get((side,i)),nodes.get((side,i+1))
            staged=[r for r in result if r["side"]==side and r["interval_start"]==i]
            good=[r for r in staged if r["status"]=="通过"]
            strict=bool(a and b and (
                np.all(np.diff([a["actual_unloading_N"],*[r["exact_unloading_N"] for r in good],b["actual_unloading_N"]])<0.)))
            full_sample=bool(a and b and good and len(good)==len(staged) and strict)
            delta=np.abs(b["forces"]-a["forces"]).max(axis=0) if a and b else None
            all_edges.append(dict(side=side,i_start=i,i_end=i+1,endpoint_static=bool(a and b),
                start_key=a["key"] if a else None,end_key=b["key"] if b else None,
                baseline_start_key=a["original_key"] if a else None,baseline_end_key=b["original_key"] if b else None,
                interior_attempted=[r["t"] for r in staged],interior_accepted=[r["t"] for r in good],
                monotone_on_checked_samples=strict,evidence="区间有限采样通过" if full_sample else "未决",
                full_interval_witness=False,endpoint_grid_delta_xyz_N=delta,
                scope="相邻归档机身参数线性内插并重建闭环；两端及采样沿同一格 ID；区间内缺连续平衡有效界",
                reason=None if full_sample else ("仅具端点证据" if not staged else "部分采样或次序未决")))
    save("D_区间采样逐点证据.json",result)
    A.table("D_双侧128区间覆盖.csv",all_edges)
    pack=[dict(side=r["side"],interval_start=r["interval_start"],t=r["t"],
          sample_id=r.get("sample_id"),status=r["status"],weak_total_N=r.get("exact_unloading_N"),
          weak_max_cell_abs_xyz_N=r.get("weak_max_abs_xyz_each_N"),weak_CoP_edge_mm=r.get("weak_CoP_actual_edge_mm"),
          weak_sole_gap_mm=r.get("weak_sole_gap_mm"),
          R_error_Nm=r.get("acceptance",{}).get("Roll_max_error_Nm"),
          force_error_N=r.get("acceptance",{}).get("force_residual_N"),
          moment_error_Nm=r.get("acceptance",{}).get("moment_residual_Nm"),
          unprojected_force_blend_eq_max=r.get("unprojected_force_blend_eq_max"),
          max_cell_projection_delta_N=r.get("max_cell_projection_delta_N")) for r in result]
    for side in "LR":
        p=nodes[side,64]
        v=p["forces"][p["ids"]//old.N==int(side=="L")]
        pack.append(dict(side=side,interval_start=63,t=1.,sample_id=idx[side,64]["frame_id"],status="064触地零载回放通过",
                         weak_total_N=0.,weak_max_cell_abs_xyz_N=np.max(abs(v),axis=0),weak_CoP_edge_mm=None,weak_sole_gap_mm=0.))
    A.table("D_末段力趋零与独立平衡.csv",pack)
    C.store_book(study,"D_区间采样原始格力")
    return result,all_edges


def main():
    assert not any(x["pack"]=="D" for x in C.journal())
    study=C.study_from_source()
    result,edges=D(study)
    calls,returned=C.journal(),C.journal("返回.jsonl")
    assert len(calls)==len(returned) and all(all(v[k]==x for k,x in c.items()) for c,v in zip(calls,returned))
    counts=Counter(r["pack"] for r in calls)
    state=read(OUT/"B_全部节点状态.json")
    first={}
    for side in "LR":
        q=[r for r in state if r["side"]==side]
        failures=[x for x in q if x["status"]!="通过"]
        prefix=failures[0]["i"]-1 if failures else 64
        er=[r for r in edges if r["side"]==side and r["evidence"]=="未决"]
        first[side]=dict(node_prefix_end=prefix,first_nonpassing_node=failures[0] if failures else None,
                         first_unresolved_interval=[er[0]["i_start"],er[0]["i_end"]] if er else None)
    save("专项验收与总账.json",dict(used=len(calls),prior=A.START,cumulative=A.START+len(calls),limit=24000,
        pack_counts={k:counts[k] for k in A.LIMITS},per_pack_limits=A.LIMITS,
        solver_status=Counter(str(r["status"]) for r in returned),node_status=Counter(x["status"] for x in state),
        first_unresolved=first,interval_evidence=Counter(x["evidence"] for x in edges),
        probed_samples=len(result),accepted_samples=sum(r["status"]=="通过" for r in result),
        proven_continuous_intervals=0,robot_promoted=0,stop="提交三方联合审核"))


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
