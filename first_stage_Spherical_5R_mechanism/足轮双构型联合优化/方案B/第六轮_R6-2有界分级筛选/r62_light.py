"""R6-2 light screen combining analytical checks and budgeted static LPs."""
from collections import Counter
import math
import sys

import numpy as np

from r62_catalog import HERE, dump, load, write_csv
import r62_model as model

def key(d, track):
    # An installed branch and its original standing phase determine legacy IK.
    return tuple(np.round([*d.lengths,d.row[2],d.row[3],d.row[4],d.radius,d.aux_radius,
                           d.wheel_ratio,*d.caster_offset,track],8))

def prepare_stand(d,sc):
    for x in (.038, 0., -.035, .075):
        g=model.stance_geometry(d,sc,np.array([x,0.,0.,0.,0.,0.,0.]))
        if g is None:
            continue
        if min(g["error"][0,[0,1,5]])<-5.e-7:
            continue
        st=model.geo.state(d,g,sc)
        main,aux=model.wheel_contacts(st,d)
        if min(min(np.r_[main[j][:,2],aux[j][:,2]]) for j in range(2))<-model.TOL:
            continue
        system=model.contact_system(st,d,("E","E"),st["feet"],np.tile(np.eye(3),(2,1,1)),full=False,
                                    cap=model.SHORT,targets=[(0,0,5.),(1,0,5.)])
        if system:
            return st,system,x
    return None,None,None

def light(result,d,record,case,feet,budget):
    sc=model.scenario(record,feet)
    stand,ss,x=prepare_stand(d,sc)
    result.update(case=case,foot_track_m=feet,standing_x_m=x)
    if ss is None:
        return dict(result,status="stance_geometry_fail")
    result.update(stand_motors_peak_deg=float(max(abs(np.rad2deg(stand["phase"])))),
                  stand_theta_half_deg=float(max(abs(np.rad2deg(stand["q"][:,:,1]).ravel()-90.))),
                  stand_W_DP_mark_mm=float(1000.*stand["gg"]["wheel_dp_mark_m"][0]),
                  stand_other_proxy_mm=float(1000.*stand["gg"]["error"][0,3]))
    ends=model.flat_endpoints(d,sc)
    end=None
    se=None
    if ends:
        end,floor=ends[0]
        result.update(wheel_terminal_floor_mm=1000.*floor,
                      wheel_terminal_motor_deg=float(max(abs(np.rad2deg(end["phase"])))),
                      wheel_terminal_main_track_mm=1000*abs(float(end["xyz"][1,4,1]-end["xyz"][0,4,1])))
        se=model.contact_system(end,d,("WA","WA"),end["feet"],np.tile(np.eye(3),(2,1,1)),
                                full=False,cap=model.SHORT,
                                targets=[(0,1,.001),(1,1,.001),(0,2,10.),(1,2,10.)])
    if se is None:
        outcome=budget.lp(ss)
        result.update(status="wheel_end_geometry_missing" if outcome.success else "stance_force_fail",
                      standing_force_status=int(outcome.status),
                      standing_peak_Nm=model.result_metrics(ss,outcome.x)["peak_Nm"] if outcome.success else None)
        return result
    sol=budget.lp(model.independent([ss,se]))
    result["endpoint_LP_status"]=int(sol.status)
    if not sol.success:
        return dict(result,status="combined_endpoint_force_fail")
    a,b=model.result_metrics(ss,sol.x[:len(ss["bounds"])]),model.result_metrics(se,sol.x[len(ss["bounds"]):])
    normals=np.array(b["forces_N"])[:,:,2]
    result.update(standing_peak_Nm=a["peak_Nm"], end_peak_Nm=b["peak_Nm"],
                  wheel_end_aux_min_N=float(normals[:,2].min()),
                  standing_friction=a["max_friction_utilization"],end_friction=b["max_friction_utilization"])
    return dict(result,status="endpoint_proxy_continuous" if max(a["peak_Nm"],b["peak_Nm"])<=model.CAP
                else "endpoint_proxy_short_only")

def clean_candidates(pool):
    cache={}
    unique=[]
    audit=[]
    for item in pool:
        d=model.make_design(item)
        code=None if d is None else key(d,item.get("track",.4))
        if d is None:
            status="missing_or_incompatible_branch"
            dedup=None
        elif code in cache:
            status="layout_alias"
            dedup=cache[code]
        else:
            status="retained"
            dedup=item["id"]
            cache[code]=dedup
            unique.append(item)
        audit.append(dict(id=item["id"],stratum=item["stratum"],status=status,
                          representative=dedup,source=item["source"],source_index=item["source_index"],
                          historical_followup="retains_source_evidence"))
    return unique,audit

def ranked_for_light(pool):
    def rank(x):
        row=x["row"]
        target=abs(float(row[7])-450.)
        # Use physical window and not proximity alone; widen the wheel coverage.
        return (target, abs(float(row[15])-42.), abs(float(row[5])-96.434858),x["id"])
    order=("R1_pass","R1_restored","R3_variable","R3_fixed","wide","other")
    groups=[[item for item in pool if item["stratum"]==name] for name in order]
    for index,group in enumerate(groups):
        group.sort(key=rank)
        if index==4:
            buckets=[[x for x in group if x["wide_band_deg"]==w] for w in (45,50,40,60)]
            groups[index]=[entry for i in range(max(map(len,buckets),default=0)) for seq in buckets
                           if i<len(seq) and (entry:=seq[i])]
    return [x for i in range(max(map(len,groups),default=0)) for seq in groups if i<len(seq) for x in (seq[i],)]

def score(item,runs):
    rr=runs.get(item["id"],[])
    hist=abs(item.get("row",[0]*16)[7]-450) if "row" in item else 0.
    grades={"endpoint_proxy_continuous":0,"endpoint_proxy_short_only":1,"combined_endpoint_force_fail":2,
            "wheel_end_geometry_missing":3,"stance_geometry_fail":4,"closure_failed":5}
    return min((grades.get(row["status"],9),max(row.get("standing_peak_Nm") or 100.,
                row.get("end_peak_Nm") or 100.), -float(row.get("stand_other_proxy_mm") or 0.),
                hist,item["id"]) for row in rr) if rr else (9,100.,0.,hist,item["id"])

def select_detail(hist,new,runs):
    selected=[]
    for label,maximum in (("R1_pass",3),("R1_restored",3),("R3_variable",6),("R3_fixed",6)):
        selected.extend(sorted((x for x in hist if x["stratum"]==label),key=lambda x:score(x,runs))[:maximum])
    for band in (45,50):
        records=sorted((x for x in hist if x.get("wide_band_deg")==band),key=lambda x:score(x,runs))
        if records:
            selected.append(records[0])
    exclude={r["id"] for r in selected}
    others=sorted((x for x in hist if x["stratum"] in ("other","wide") and x["id"] not in exclude),
                  key=lambda x:score(x,runs))
    selected.extend(others[:24-len(selected)])
    compact=[]
    for t in (.25,.30,.35,.20):
        rr=sorted((x for x in new if x["compact"] and x["track"]==t),key=lambda x:score(x,runs))
        compact.extend(x for x in rr[:(2 if t in (.25,.30) else 1)] if score(x,runs)[0]<=3)
    exclude={r["id"] for r in compact}
    other=sorted((x for x in new if x["id"] not in exclude),key=lambda x:score(x,runs))
    return selected, compact+other[:12-len(compact)]

def main():
    cases=load(HERE/"R6-2_候选输入.json")
    hist,index=clean_candidates(cases["history"])
    budget=model.Budget("轻筛",2000)
    runs={}
    output=[]
    for role, pool in (("control",cases["controls"]),("new",cases["proposals"]),("historical",ranked_for_light(hist)[:1453])):
        for x in pool:
            tag=x["id"]
            design=model.make_design(x)
            group=[]
            for case, feet in model.track_cases(x):
                budget.select(f"{tag}/{case}",1)
                raw=dict(id=tag, stratum=x["stratum"], role=role,track_m=x.get("track",.4),case=case,
                         foot_track_m=feet,anchor_id=x.get("anchor_id"),source=x.get("source"),
                         source_index=x.get("source_index"),evidence="ideal_level_corner_endpoint_screen")
                try:
                    res=light(raw,design,x,case,feet,budget) if design else dict(raw,status="closure_failed")
                except model.BudgetLimit:
                    res=dict(raw,status="light_budget_not_evaluated")
                group.append(res)
                output.append(res)
            runs[tag]=group
        print(f"R6-2 light {role}: {len(pool)} configurations, {budget.count} cumulative solver calls",flush=True)
    candidates,new=select_detail(hist,cases["proposals"],runs)
    write_csv("R6-2_历史去重.csv", index)
    write_csv("R6-2_轻筛逐工况.csv",output)
    dump("R6-2_详细候选输入.json",dict(controls=cases["controls"],historical=candidates,new=new))
    dump("R6-2_轻筛验收.json",dict(unique_historical=len(hist),historic_rows=len(index),
         statuses=dict(Counter(x["status"] for x in output)),
         proposed_new_attempted=len({x["id"] for x in output if x["role"]=="new"}),
         detailed_selected_historical=[(x["id"],x["stratum"]) for x in candidates],
         detailed_selected_new=[(x["id"],x["track"]) for x in new], budget=budget.summary(),
         light_evidence="Corner-force endpoint proxy, no ankle, pressure or complete mechanical path indicated"))

if __name__=="__main__":
    main()

