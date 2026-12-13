"""Matched nine-point screen, independent pressure replays and neighbor selection."""
import argparse
from itertools import product
from grid_core import *


def run_screen():
    assert read("回归及闭环关口.json")["ok"]
    reg=read("执行登记与输入指纹.json")
    seeds=reg["seeds"]
    log=Ledger("screen","九点同额度")
    neutral=Ledger("compat","九点水平站立")
    with n.free_roll_model():
        for cfg in reg["configurations"]:
            with neutral.at(cfg["id"]):
                e0=search.stand_checks(neutral,cfg,c.case_setup(cfg),seeds)
                append("九点E0站立.jsonl",dict(id=cfg["id"],config=cfg,result=e0))
                print(cfg["id"],"E0",e0["status"],flush=True)
        for cfg in reg["configurations"]:
            with log.at(cfg["id"]):
                setup=c.case_setup(cfg)
                for side in ("R","L"):
                    rows=search.side_tests(log,cfg,setup,seeds,side)
                    passes=[]
                    for event in EVENTS:
                        cand=[v for v in rows if v["event"]==event and v["record"]["accepted"]]
                        passes.append(min((cv.value(v["record"],event) for v in cand),default=None))
                    for row in rows:append("九点双侧逐案.jsonl",row)
                    print(cfg["id"],side,passes,"calls",log.count,flush=True)


def run_verify():
    cfgs=config_map()
    log=Ledger("verify","双侧接触重建")
    raw=lines("九点双侧逐案.jsonl")
    all_proofs=[]
    mirror=[]
    cap_checks=[]
    e0={q["id"]:q["result"]["accepted"] for q in lines("九点E0站立.jsonl")}
    with n.free_roll_model():
        for id,cfg in cfgs.items():
            setup=c.case_setup(cfg)
            with log.at(id):
                for event in EVENTS:
                    pool=[q for q in raw if q["name"]==id and q["event"]==event and q["record"]["accepted"]]
                    if event=="ground":
                        # A bilateral LP with exactly zero load is also a
                        # candidate standing geometry. Rebuild its right-only
                        # or left-only pressure matrix, without trusting the
                        # bilateral solution as a single-support certificate.
                        for side in ("R","L"):
                            spare=[q for q in raw if q["name"]==id and q["event"]=="remaining"
                                  and q["support"]==side and q["record"]["accepted"]
                                  and q["record"]["unload_normal_N"]<1.e-5]
                            if spare:
                                q=min(spare,key=lambda x:x["record"]["peak_Nm"])
                                pp=cv.recheck(log,cfg,setup,"ground",side,q["pose"],0.,
                                              "zero_residual_pose_exact_support",q["trial"])
                                all_proofs.append(pp)
                                append("主工况独立双侧压力见证.jsonl",pp)
                                if pp["independent_accept"]:
                                    pool.append(dict(q,event="ground",record=pp["fit"]))
                    points=[]
                    for side in ("R","L"):
                        q=min((q for q in pool if q["support"]==side),key=lambda q:cv.value(q["record"],event),default=None)
                        if not q:continue
                        proof=cv.recheck(log,cfg,setup,event,side,q["pose"],q["raise_m"],"own_side",q["trial"])
                        points.append(proof);all_proofs.append(proof)
                        append("主工况独立双侧压力见证.jsonl",proof)
                    eligible=[x for x in points if x["independent_accept"]]
                    if not eligible:continue
                    top=min(eligible,key=lambda r:cv.value(r["fit"],event))
                    mate="L" if top["support"]=="R" else "R"
                    mir=np.asarray(top["pose"])*c.BODY_MIRROR
                    q=cv.recheck(log,cfg,setup,event,mate,mir,top["raise_m"],"reflect_best_same_event",top["support"])
                    points.append(q);all_proofs.append(q)
                    append("主工况独立双侧压力见证.jsonl",q)
                    if q["independent_accept"]:
                        ss=[c.pose_at(cfg,*setup,p["pose"],p["support"],p["raise_m"]) for p in (top,q)]
                        z=cr.mirror(*ss)
                        z.update(point=id,event=event,source_side=top["support"],opposite_side=mate,
                           reflected_metric_difference=cv.value(q["fit"],event)-cv.value(top["fit"],event),
                           ankle_signed_delta_Nm=(np.asarray(top["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[::-1]*[-1.,1.,-1.]
                                                 -q["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]))
                        mirror.append(z)
                    if event=="remaining":continue
                    for side in ("R","L"):
                        feasible=[x for x in points if x["support"]==side and x["independent_accept"]
                            and x["fit"]["peak_Nm"]<=CAP+1e-7]
                        if not feasible:continue
                        f=min(feasible,key=lambda x:x["fit"]["peak_Nm"])
                        ds,sc,feet,law,nt=setup
                        st=c.pose_at(cfg,*setup,f["pose"],side,f["raise_m"])
                        cap=c.assess(log,f"{id}/{side}/{event}/cap",st,ds,law,side,f["raise_m"],zero=True,
                                  cap=CAP,basis="highs-ds",certificate=True)
                        cap_checks.append(dict(id=id,event=event,support=side,candidate=f["method"],cap=CAP,result=cap))
            print(id,"independent",log.count,flush=True)
    summary={q["id"]:q for q in cv.summary(all_proofs)}
    for id in cfgs:
        r=summary.setdefault(id,dict(id=id))
        r["E0_pass"]=e0[id]
        for event in EVENTS:
            a=r.setdefault(event,dict(worse=None,R=None,L=None,diff_R_minus_L=None,proof_R=None,proof_L=None))
            if event=="remaining":a["formal_both"]=bool(e0[id] and a["worse"] is not None and abs(a["worse"])<=1.e-5)
            else:a["formal_both"]=bool(e0[id] and a["worse"] is not None and
                  {p["support"] for p in cap_checks if p["id"]==id and p["event"]==event and p["result"]["accepted"]}=={"R","L"})
    store("独立双侧验收与汇总.json",dict(results=summary,formal_cap_replays=cap_checks,mirror=mirror))
    tab("镜像与闭环残差.csv",mirror)


def mapping():
    q=read("独立双侧验收与汇总.json")
    return q["results"]


def margin_flags(edge):
    thresholds=dict(continuous_motor_Nm=.05,pressure_kPa=.02,CoP_mm=.05,active_deg=.05,theta_deg=.05,friction=.001)
    flags={}
    for side in ("R","L"):
        v=edge["proof_"+side]
        if v is None:
            flags[side]="missing independent witness"
            continue
        r=v["fit"]["margins"]
        flags[side]={q:r[q] for q,t in thresholds.items() if r.get(q) is not None and r[q]<=t}
    return flags


def grid_edges(points):
    rows=[]
    for x,y,event in product(LEVELS,LEVELS,EVENTS):
        for step in ((1,0),(0,1)):
            if x+step[0] not in LEVELS or y+step[1] not in LEVELS:continue
            start=f"O{x}P{y}";end=f"O{x+step[0]}P{y+step[1]}"
            a,b=(points[k][event] for k in (start,end))
            delta=b["worse"]-a["worse"] if a["worse"] is not None and b["worse"] is not None else None
            if a["formal_both"] and b["formal_both"]:label="both_formal"
            elif a["formal_both"] or b["formal_both"]:label="one_endpoint_formal"
            elif delta is None:label="missing_evidence"
            elif delta< -1e-7:label="improved_short_of_threshold"
            else:label="no_improvement_short_of_threshold"
            rows.append(dict(event=event,variable="OC" if step[0] else "PE",start=start,end=end,
                             end_at_minus4=bool(x+step[0]==4 if step[0] else y+step[1]==4),
                             from_worse=a["worse"],to_worse=b["worse"],end_minus_start=delta,
                             from_pass_both=a["formal_both"],to_pass_both=b["formal_both"],
                             from_R_L=[a["R"],a["L"]],to_R_L=[b["R"],b["L"]],
                             from_boundary_flags=margin_flags(a),to_boundary_flags=margin_flags(b),
                             label=label))
    assert len(rows)==36
    return rows


def select():
    pts=mapping();edges=grid_edges(pts)
    def ending(id,e):return [x for x in edges if x["event"]==e and id in (x["start"],x["end"])]
    def remaining(id):
        w=pts[id]["remaining"]["worse"]
        return 200. if w is None else w
    def zero(id,event):
        w=pts[id][event]["worse"]
        return 200. if w is None else w
    named=[p for p,v in pts.items() if p!=MID and all(v[e]["worse"] is not None for e in EVENTS)]
    def primary(id):
        v=pts[id]
        connects=sum(x["label"]=="both_formal" for e in ("ground","air") for x in ending(id,e))
        return (-sum(v[e]["formal_both"] for e in ("ground","air")),-connects,round(remaining(id),7),
                max(zero(id,"ground"),zero(id,"air")),zero(id,"air"))
    chosen=[]
    notes=[]
    if named:
        lead=min(named,key=primary);chosen.append(lead)
        notes.append(dict(id=lead,selection="both-side formal events, neighboring formal samples, then lower residual and peak",
                          own={e:pts[lead][e]["worse"] for e in EVENTS},incident=ending(lead,"ground")+ending(lead,"air")))
        bench=[id for id in named if id!=lead and any(q["label"]=="both_formal" for e in ("ground","air") for q in ending(id,e))]
        if not bench:bench=[id for id in named if id!=lead and any(x for x in ending(lead,"ground") if id in (x["start"],x["end"]))]
        def alternative(id):
            v=pts[id]
            best=[v["ground"]["proof_"+i]["fit"] for i in ("R","L") if v["ground"]["proof_"+i]]
            if not best:return (200.,200.,200.)
            return (max(x["margins"]["continuous_motor_Nm"]<0. for x in best),
                    max(np.max(abs(np.asarray(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1])) for x in best),
                    -min(x["margins"]["CoP_mm"] for x in best))
        if bench:
            alt=min(bench,key=alternative);chosen.append(alt)
            notes.append(dict(id=alt,selection="formal or nearby contrast, then lower absolute pitch at ground and CoP margin",
                        own={e:pts[alt][e]["worse"] for e in EVENTS}))
    store("代表点及诊断初值登记.json",dict(ids=[MID,*chosen],lead=chosen[0] if chosen else MID,select=notes,
                  source_poses={id:{e:{i:dict(pose=pts[id][e]["proof_"+i]["pose"],
                      source=pts[id][e]["proof_"+i]["method"]) if pts[id][e]["proof_"+i] else None for i in ("R","L")}
                      for e in EVENTS} for id in [MID,*chosen]},
                  adaptation="First all seven fixed diagnostics. At most three optimizations for each side of the lead.",
                  time=datetime.now().astimezone().isoformat(timespec="seconds")))
    tab("十二条相邻边分事件比较.csv",edges)
    print("selected reps",MID,chosen,flush=True)


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("phase",choices=("screen","verify","select"))
    dict(screen=run_screen,verify=run_verify,select=select)[a.parse_args().phase]()

