"""Independent fixed-pose diagnostic checks and final accounting for R6-2."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from r62_catalog import HERE, dump, load, write_csv
import r62_detailed as detail
import r62_model as m


def existing_budget():
    light=detail.read_jsonl(HERE/"R6-2_调用_轻筛.jsonl")
    detailed,sources=detail.detailed_calls()
    assert [x["call"] for x in light]==list(range(1,len(light)+1))
    assert len(light)<=8000 and len(detailed)<=14000
    return light,detailed,sources


def pressure_system(st,design,mode,targets,cap,passive):
    axes=(st["axes"],st["base"],st["goal"]) if passive else None
    matrix=m.contact_system(st["st"],design,mode,st["stance"],st["orientation"],
                            shape=detail.FOOT_SHAPE,cap=cap,targets=targets,axis_data=axes,
                            motor_extra=st["extra"])
    return matrix


def full_pressure_residual(st,design,mode,targets,cap,budget):
    # Minimize the largest absolute ankle moment residual while preserving
    # all other inequalities. This is a diagnostic, not an eligible path.
    relaxed=pressure_system(st,design,mode,targets,cap,False)
    axis=pressure_system(st,design,mode,targets,cap,True)
    if relaxed is None or axis is None:
        return {"status":"pressure_geometry"}
    H=axis["ankle_rows"].reshape(4,-1)
    rhs=axis["ankle_target"].reshape(-1)
    out=dict(obj=np.r_[np.zeros(len(relaxed["obj"])),1.],
             eq=sparse.hstack((sparse.csr_matrix(relaxed["eq"]),sparse.csr_matrix((len(relaxed["b"]),1))),format="csr"),
             b=relaxed["b"], bounds=[*relaxed["bounds"],(0.,None)],
             ub=sparse.vstack((
                 sparse.hstack((relaxed["ub"],sparse.csr_matrix((len(relaxed["u"]),1)))),
                 sparse.csr_matrix(np.column_stack((np.r_[H,-H],-np.ones(8))))),format="csr"),
             u=np.r_[relaxed["u"],rhs,-rhs])
    sol=detail.solve_pressure(out,budget)
    result={"status":int(sol.status),"message":str(sol.message)}
    if sol.success:
        result.update(minimum_abs_axis_peak_Nm=float(sol.fun),
                      residual_components_Nm=(H@sol.x[:-1]-rhs).reshape(2,2).tolist(),
                      motor_peak_at_min_residual_Nm=m.result_metrics(relaxed,sol.x[:-1])["peak_Nm"])
    return result


def check_pose(rec,row,budget,laws,neutral,tag):
    scope=dict(id=rec["id"],pair_case=row["pair_case"],attempt=row["attempt"],
               checkpoint=tag,source_step=row.get("step"))
    if tag=="E1_candidate":
        diagnostic=row["E1_search_diagnostic"]
        body=np.asarray(diagnostic["candidate_body_pose"])
        feet=None
        mode=("E","E")
        targets=[(0,0,0.)]
    else:
        body=np.asarray(row["body_pose"])
        feet=np.asarray(row["stance_reference_m"])
        mode=tuple(row.get("contact_mode",("E","E")))
        targets=[(0,0,5.),(1,0,5.)] if row["step"]==0 else []
        if row["step"] in (16,48):
            targets=[(0,0,0.)]
        if row["step"]==56:
            targets=[(0,0,5.)]
        if 72<=row["step"]<=80:
            targets=[(0,2,5.*(row["step"]-72)/8.)]
    sc=m.scenario(rec,row["foot_track_m"],row["window_deg"],row["theta_half_deg"])
    design=m.make_design(rec)
    if feet is None:
        feet=m.lat.anchors(sc)
    st=detail.state(design,sc,body,feet,detail.STANCE,row["topology"],laws,neutral)
    geometry=detail.clean_geometry(st,mode)
    scope.update(body_pose=body.tolist(),contact_mode=mode,geometry_status=geometry,**{
        k:v for k,v in detail.sample_metrics(st).items() if k!="body_pose"})
    if geometry is not None:
        return scope
    strict=pressure_system(st,design,mode,targets,m.CAP,True)
    if strict is None:
        return dict(scope,geometry_status="pressure_support_geometry")
    base=detail.solve_pressure(strict,budget)
    scope.update(strict_status=int(base.status),strict_message=str(base.message))
    if base.success:
        return dict(scope,strict_metrics=m.result_metrics(strict,base.x))
    short=pressure_system(st,design,mode,targets,m.SHORT,True)
    alternative=detail.solve_pressure(short,budget)
    scope.update(short_status=int(alternative.status),short_message=str(alternative.message))
    if alternative.success:
        scope["short_metrics"]=m.result_metrics(short,alternative.x)
    scope["diagnostic_minimax_passive"]=full_pressure_residual(st,design,mode,targets,m.CAP,budget)
    return scope


def paired(summary,selected):
    out=[]
    for rec in selected:
        detail_rows=[r for r in summary if r["id"]==rec["id"]]
        for slot,feet in m.track_cases(rec):
            rows=[r for r in detail_rows if r.get("pair_case")==slot]
            best=max(rows,key=lambda r:r.get("n_pointwise",0),default={})
            candidates=[r["E1_search_diagnostic"] for r in rows
                        if "candidate_peak_Nm" in r.get("E1_search_diagnostic",{})]
            best_e1=min(candidates,key=lambda x:x["candidate_peak_Nm"],default={})
            out.append(dict(id=rec["id"],stratum=rec["stratum"],anchor_id=rec.get("anchor_id",""),
                            ball_center_track_mm=rec.get("track",.4)*1000,expected_foot_track_mm=feet*1000,
                            pair_case=slot,attempts=len(rows),best_pointwise_frames=best.get("n_pointwise",0),
                            last_pointwise_event=best.get("last_pointwise_event"),
                            last_coupled_event=best.get("last_coupled_event"),attempt=best.get("attempt"),
                            fixed_local_E1_min_motor_Nm=best_e1.get("candidate_peak_Nm"),
                            fixed_local_E1_max_ankle_residual_Nm=(max(abs(np.asarray(
                                best_e1["candidate_passive_residual_Nm"])).ravel()) if best_e1 else None),
                            chain_complete=any(r.get("chain_complete") for r in rows)))
    return out


def main():
    out=HERE/"R6-2_独立复核.json"
    if out.exists():
        raise SystemExit("Review artifact already exists")
    info=load(HERE/"R6-2_详细候选输入.json")
    selected=[*info["controls"],*info["historical"],*info["new"]]
    by_id={r["id"]:r for r in selected}
    summary=detail.read_jsonl(HERE/"R6-2_详细实时摘要.jsonl")
    traces=detail.read_jsonl(HERE/"R6-2_详细实时逐帧.jsonl")
    light,detailed,sources=existing_budget()
    old_review=detail.read_jsonl(HERE/"R6-2_调用_复核.jsonl")
    if old_review:
        raise SystemExit("Existing review call log must be included before retry")
    budget=m.Budget("复核",2000,len(light)+len(detailed))
    laws,neutral=detail.setup()
    checks=[]
    prepared=paired(summary,selected)
    target_ids={x["id"] for x in prepared if x["stratum"] in ("control","compact")}
    target_ids.update(x["id"] for x in sorted(
        (x for x in prepared if x["fixed_local_E1_min_motor_Nm"] is not None),
        key=lambda x:x["fixed_local_E1_min_motor_Nm"])[:6])
    for pair in prepared:
        rec=by_id[pair["id"]]
        if rec["id"] not in target_ids:
            continue
        ids=rec["id"],pair["pair_case"]
        opens=[r for r in traces if (r["id"],r["pair_case"])==ids and "body_pose" in r and
               r["status"]!="pointwise_pass"]
        if opens:
            row=max(opens,key=lambda r:r["step"])
            budget.select(f"{rec['id']}/{row['pair_case']}/fixed_path",12)
            checks.append(check_pose(rec,row,budget,laws,neutral,"fixed_path"))
        candidates=[r for r in summary if (r["id"],r["pair_case"])==ids and
                    "candidate_peak_Nm" in r.get("E1_search_diagnostic",{})]
        if candidates:
            row=min(candidates,key=lambda r:r["E1_search_diagnostic"]["candidate_peak_Nm"])
            budget.select(f"{rec['id']}/{row['pair_case']}/E1_candidate",12)
            checks.append(check_pose(rec,row,budget,laws,neutral,"E1_candidate"))
    write_csv("R6-2_足端距详细对照.csv",list(detail.json_csv_rows(prepared)))
    write_csv("R6-2_独立失败姿态复核.csv",list(detail.json_csv_rows(checks)))
    counts=Counter(r["status"] for r in summary)
    tries=Counter(r["id"] for r in summary)
    assert len(by_id)==39 and set(tries)==set(by_id)
    seed_counts={cfg:len({x["attempt"] for x in summary if x["id"]==cfg}) for cfg in tries}
    assert max(seed_counts.values())<=6
    compact_slsqp={cfg:len({r["config"] for r in detailed
                          if r["config"].split("/")[0]==cfg and r["method"]=="SLSQP"})
                   for cfg in tries if by_id[cfg].get("compact")}
    assert max(compact_slsqp.values(),default=0)<=6
    review=detail.read_jsonl(HERE/"R6-2_调用_复核.jsonl")
    assert len(review)==budget.count
    assert len(light)+len(detailed)+len(review)<=24000
    results=dict(
        detailed_statuses=counts,distinct_configurations=len(tries),detailed_attempts=len(summary),
        scope_note="Fixed-pose checks diagnose the local family. Relaxing a passive equation never counts toward promotion.",
        pair_cases=len(prepared),templates_per_configuration=seed_counts,
        compact_optimizer_start_keys=compact_slsqp,
        E0_distinct=sum(any(x.get("n_pointwise",0)>=1 for x in summary if x["id"]==cfg)
                                               for cfg in tries),
        E1_distinct=sum(any(x.get("n_pointwise",0)>=17 for x in summary if x["id"]==cfg) for cfg in tries),
        completed_chains=[r for r in summary if r.get("chain_complete")],
        maximum_pointwise_frames=max(r.get("n_pointwise",0) for r in summary),
        checks=checks,budget=dict(light=len(light),detailed=len(detailed),review=len(review),
                                  total=len(light)+len(detailed)+len(review),
                                  remaining_by_stage=dict(light=8000-len(light),detailed=14000-len(detailed),
                                                          review=2000-len(review)),
                                  detailed_source_logs=sources),
        source_sha256={name:sha256((HERE/name).read_bytes()).hexdigest() for name in (
            "r62_detailed.py","r62_model.py","r62_review.py","R6-2_详细候选输入.json",
            "R6-2_详细实时逐帧.jsonl","R6-2_详细实时摘要.jsonl","R6-2_调用_复核.jsonl")})
    dump(out.name,results)
    print(results["budget"],len(checks),results["maximum_pointwise_frames"],flush=True)


if __name__=="__main__":
    main()