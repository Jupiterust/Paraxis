"""Full contact witnesses for the signed normal split gate. The analytic phase runs first."""
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

import normal_split as ns
from normal_split import old, OUT, PRIOR, START, LIMIT, TOTAL, EPS, read, save


def lp(pack, frame, label, model, method):
    count = old.journal()
    number = sum(v["pack"] == pack for v in count)
    assert len(count) < 32 and number < LIMIT[pack] and START + len(count) < 24000
    call = dict(id=len(count)+1, pack=pack, pack_call=number+1, frame_id=frame, label=label,
                method=method, started=ns.now())
    old.write("调用.jsonl", call)
    returned = dict(call, status="exception")
    try:
        r = linprog(model["obj"], A_ub=model["ub"], b_ub=model["u"], A_eq=model["eq"], b_eq=model["b"],
                    bounds=model["bounds"], method=method, options=dict(time_limit=16.,
                    primal_feasibility_tolerance=1e-9, dual_feasibility_tolerance=1e-9))
        returned.update(status=int(r.status), message=r.message)
    finally:
        old.write("返回.jsonl", dict(returned, ended=ns.now()))
    return r


def split_model(s, a, fixed):
    m = s["mat"]
    t0, row = old.gate.roll_map(s)
    goal = s["spring_Roll_Nm"] - t0
    assert np.array_equal(m["eq"][-1], m["force"][0,0,2])
    split_row = sparse.csr_matrix(m["eq"][-1][None, :])
    if fixed:
        model = old.gate.with_eq(dict(m,b=np.r_[m["b"][:-1],a["exact_Fz_LR_N"][0]]), row, goal)
    else:
        lo, hi = a["positive_intersection_L_N"]
        model = dict(m, eq=sparse.csr_matrix(m["eq"][:-1]), b=m["b"][:-1],
                     ub=sparse.vstack([m["ub"], split_row, -split_row, row, -row], format="csr"),
                     u=np.r_[m["u"], hi, -lo, goal+EPS, -goal+EPS])
    # CoP rows contain (a·p−h)Fz, so they depend on the new nodal force sum.
    # Verify every coefficient against the 5 mm inward limits and world points.
    expected = np.zeros((8,len(m["obj"])))
    for j, (side, role, band, point, cap) in enumerate(m["points"]):
        assert role == 0
        x,y,_ = (point-s["st"]["stance"][side]) @ s["st"]["orientation"][side]
        expected[side*4:side*4+4,j*3+2] = [x-.025,-.145-x,y-.045,-.045-y]
    start = 8*m["point_count"]+20
    assert np.max(abs(m["ub"][start:start+8].toarray()-expected)) < 1e-12
    assert np.max(abs(m["u"][start:start+8])) == 0.
    return model


def independent_check(study, s, row, r, fixed, tag):
    forces = np.asarray(r.x[:-1]).reshape(-1,3)
    ids = s["ids"]
    total = np.stack([forces[ids//old.N == j].sum(axis=0) for j in range(2)])
    assert min(total[:,2]) > 0
    # Only the last equation of the inherited model is tied to the old split.
    # Keep that row for independent validation and substitute the actual witness share.
    original = s["mat"]
    replica = dict(s, mat=dict(original,b=np.r_[original["b"][:-1],total[0,2]]),desired=total[:,2])
    record = dict(frame_id=s["key"], i=row["i"], side=row["side"], method=tag,
                  split_mode="精确分载" if fixed else "在必要区间内开放", solver_status=0)
    study.keep(replica, record, r.x, tag)
    lower, upper = row["interval_L_N"]
    required = row["constant_Nm"]+row["D_m"]*total[0,2]
    record.update(actual_Fz_LR_N=total[:,2], actual_unloading_N=total[1 if row["side"]=="L" else 0,2],
                  actual_split_minus_exact_N=total[:,2]-row["exact_Fz_LR_N"],
                  algebraic_moment_difference_residual_Nm=required-row["delta_tau_Nm"],
                  actual_split_distance_to_needed_interval_N=min(total[0,2]-lower,upper-total[0,2]),
                  algebraic_vs_direct_roll_difference_Nm=required-np.diff(record["Roll_shared_needed_Nm"])[0]*-1,
                  pressure_margin_kPa=80.-record["pressure_peak_kPa"],
                  friction_margin_fraction=1.-record["friction_facet_fraction"])
    assert record["Roll_max_error_Nm"] <= EPS
    assert abs(record["algebraic_moment_difference_residual_Nm"]) <= 2*EPS
    assert abs(record["algebraic_vs_direct_roll_difference_Nm"]) < 1e-8
    assert record["actual_split_distance_to_needed_interval_N"] >= 0.
    assert record["leg_margin_Nm"] >= -1e-7
    assert record["active_reserve_deg"] >= -1e-7 and record["theta_margin_deg"] >= -1e-7
    if fixed:
        assert max(abs(record["actual_split_minus_exact_N"])) < 1e-8
    return record


def full_check(study, row, pack):
    s = study.frame(row["i"],row["side"])
    result = {k:row[k] for k in ("i","side","frame_id","source_frame_id","physical_support","physical_unloading",
                               "original_Fz_LR_N","exact_Fz_LR_N","interval_L_N","original_gap_Nm")}
    result.update(status="未决", attempts=[], primary=None, independent=None)
    if not row["dual_positive"]:
        result.update(status="已证阻断", reason="必要区间与双足正载物理域无交集")
        return result
    for fixed in ([True,False] if row["exact_two_positive"] else [False]):
        model=split_model(s,row,fixed)
        fit=lp(pack,s["key"],"fixed_analytic_split" if fixed else "free_normal_inside_interval",model,"highs-ipm")
        result["attempts"].append(dict(fixed=fixed,status=int(fit.status),message=fit.message))
        if fit.success:
            try:
                record=independent_check(study,s,row,fit,fixed,"IPM")
            except AssertionError as exc:
                result["attempts"][-1].update(validation="未通过", diagnostic=str(exc))
                study.witnesses.pop(f'{row["i"]:03d}_{row["side"]}_IPM',None)
                continue
            result.update(status="通过", reason="原始逐格向量独立重算通过", primary=record)
            if pack == "B":
                check=lp("D",s["key"],"independent_same_physical_case", model,"highs-ds")
                result["attempts"].append(dict(fixed=fixed,status=int(check.status),message=check.message))
                if not check.success:
                    result.update(status="未决",reason="独立求解未通过")
                    return result
                try:
                    result["independent"]=independent_check(study,s,row,check,fixed,"DS")
                except AssertionError as exc:
                    result.update(status="未决",reason="独立求解的逐格验收未通过",detail=str(exc))
                    study.witnesses.pop(f'{row["i"]:03d}_{row["side"]}_DS',None)
            return result
    return result


def export(study, analytics, results, condition):
    save("完整配载与独立验收.json", results)
    old.tab("原分载与反求分载配对矩阵.csv",[
        {k:v for k,v in r.items() if k not in ("primary","independent")} |
        {kind+"_actual_unloading_N":r[kind]["actual_unloading_N"] if r[kind] else None
         for kind in ("primary","independent")} for r in results])
    clean=[dict(frame=r["frame_id"],side=r["side"],kind=k,**{
           field:r[k][field] for field in ("actual_Fz_LR_N","Roll_elastic_minus_required_Nm","Pitch_Nm","leg_margin_Nm",
               "leg_worst_axis","Pitch_reserve_Nm","Pitch_worst_leg","active_reserve_deg","active_worst_axis","theta_margin_deg",
               "CoP_reserve_mm","pressure_margin_kPa","friction_margin_fraction","pressure_leg_cell","facet_leg_cell",
               "force_residual_N","moment_residual_Nm","algebraic_moment_difference_residual_Nm","pressure_vector_key")})
           for r in results for k in ("primary","independent") if r[k]]
    if clean:
        old.tab("配载逐帧全精度裕量.csv",clean)
    rows=[]
    for side in "LR":
        last = None
        known=[]
        for i in (0,1,16,32,48,63,64):
            q=next((r for r in results if r["i"]==i and r["side"]==side),None)
            a=next((r for r in analytics if r["i"]==i and r["side"]==side),None)
            j=1 if side=="L" else 0
            original=study.raw[i]["foot_load_N"][1][2] if i not in (0,64) else (73.575 if i==0 else 0.)
            actual=original if i in (0,64) else q["primary"]["actual_unloading_N"] if q and q["status"]=="通过" else None
            delta=actual-last if actual is not None and last is not None else None
            status="既有端点回放" if i in (0,64) else q["status"] if q else "未查"
            rows.append(dict(i=i,side=side,frame_id=(study.ex[i]["frame_id"]+("/strict_reflect" if side=="R" else "")),
                             physical_unloading="LR"[j],original_unloading_N=original,
                             analytically_needed_unloading_N=a["exact_unloading_N"] if a else None,
                             feasible_unloading_N=actual,status=status,change_since_previous_checked_N=delta,
                             rise=delta>0 if delta is not None else None,
                             sign_anomaly=(actual<0. or actual>TOTAL) if actual is not None else None,
                             early_zero=(actual==0. and i<64) if actual is not None else None, interval_witness=False))
            if actual is not None:
                last=actual
                known.append(i)
    old.tab("双侧卸载样点顺序与覆盖.csv",rows)
    xyz,area=study.board
    arrays=dict(cell_center_E_mm_each_foot=xyz*1000,cell_effective_area_mm2_each_foot=area*1e6)
    index={}
    for key, vec in study.witnesses.items():
        index[key]=dict(frame_id=vec["frame_id"],tag=vec["tag"],point_count=len(vec["forces"]))
        for k,v in (("_points_world_m","positions"),("_force_world_N","forces"),("_grid_global_0based","grid_global_0_based")):
            arrays[key+k]=vec[v]
    np.savez_compressed(OUT/"逐材料格坐标有效面积及三向力.npz",**arrays)
    save("逐材料格配载索引.json",index)
    calls,returns=old.journal(),old.journal("返回.jsonl")
    assert [x["id"] for x in calls]==[x["id"] for x in returns]
    totals=Counter(x["pack"] for x in calls)
    save("专项验收与总账.json",dict(prior=START, used=len(calls), max_calls=32, cumulative=START+len(calls),
         project_max=24000, counts={k:totals[k] for k in LIMIT}, gate_C_enabled=condition, robot_promoted=0,
         archive_replay_endpoints_per_side=[0,64],
         all_reviewed_source_nodes_per_side=[0,1,16,32,48,63,64],
         observed_wheel_closure_support="frozen foot-only poses",
         omitted_source_nodes_per_side=sorted(set(range(65))-{0,1,16,32,48,63,64}),
         cases=[dict(i=r["i"],side=r["side"],status=r["status"],reason=r.get("reason")) for r in results],
         proven_continuous_intervals=0, no_CAD=True, stop="提交三方联合审核"))


def main():
    assert not old.journal(), "归档已含调用，请使用只读验收"
    study, archive, data = ns.gate_one()
    results=[]
    for row in data:
        results.append(full_check(study,row,"B"))
        save("B_优先工况实时验收.json",results)
        print("B",row["i"],row["side"],results[-1]["status"],results[-1].get("reason"),flush=True)
    condition=all(r["status"]=="通过" and r["independent"] for r in results)
    if condition:
        with np.load(PRIOR/"逐材料格有效面积坐标和三向反力.npz",allow_pickle=False) as grid:
            for i in (16,32,48):
                for side in "LR":
                    row=ns.analytic(study,i,side,archive,grid)
                    data.append(row)
                    results.append(full_check(study,row,"C"))
                    save("C_条件工况实时验收.json",results[4:])
                    print("C",i,side,results[-1]["status"],flush=True)
    save("归档原分载回放与必要区间.json",data)
    old.tab("逐侧必要分载与容差区间.csv",
            [{k:v for k,v in r.items() if k not in ("original","original_grid_replay")} for r in data])
    export(study,data,results,condition)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
