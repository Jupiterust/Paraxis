"""Refit the fore-aft coordinate on archived E0–E1 seed paths."""
from collections import Counter
import json

import numpy as np
from scipy.linalg import LinAlgError

from r62_catalog import HERE, dump, load, write_csv
import r62_detailed as detail
import r62_model as m


def pitch_balance(st,left_load):
    # The pressure-center numerator balances the two passive moments
    # for a vertical trial wrench, without division by a vanishing foot load.
    press=np.array([left_load,15.*m.G-left_load])
    moment=np.zeros(2)
    for side,load_n in enumerate(press):
        sole_xy=np.r_[st["stance"][side,:2],0.]
        axes=st["axes"][side,:2]
        shift=np.cross(sole_xy-st["base"][side,:2],[0.,0.,load_n])
        offset=np.einsum("ij,ij->i",axes,shift)
        unit=np.cross(np.eye(3)[:2],[0.,0.,1.]).T
        cop_numerator=np.linalg.solve(axes@unit,st["goal"][side]-offset)
        moment+=sole_xy[:2]*load_n+cop_numerator
    return float(moment[0]/(15.*m.G)-st["st"]["cg"][0])


def trim_x(design,sc,topology,body,last_x,sole,laws,neutral,budget,step):
    grid=np.unique(np.r_[last_x,body[0],last_x+np.linspace(-.035,.035,7)])
    grid=grid[(grid>=detail.POSE_BOUNDS[0][0])&(grid<=detail.POSE_BOUNDS[0][1])]
    def residual(x):
        trial=body.copy()
        trial[0]=x
        st=detail.state(design,sc,trial,sole,detail.STANCE,topology,laws,neutral)
        if detail.clean_geometry(st,("E","E")):
            raise ValueError("outside continuous fixed-foot geometry")
        cg_y=st["st"]["cg"][1]
        fraction=np.clip((stance_y_max-cg_y)/(stance_y_max-stance_y_min),0.,1.)
        return pitch_balance(st,0. if step==16 else fraction*15.*m.G)
    stance_y_min,stance_y_max=sole[:,1]
    if stance_y_max-stance_y_min<.01:
        return body,float("nan")
    points=[]
    for x in grid:
        try:
            points.append((float(x),residual(x)))
        except (LinAlgError,ValueError):
            points.append((float(x),None))
    candidates=[]
    for (x,a),(y,b) in zip(points,points[1:]):
        if a is not None and b is not None and a*b<0.:
            candidates.append((x,y))
    if candidates:
        bracket=min(candidates,key=lambda z:abs(.5*sum(z)-last_x))
        try:
            fit=budget.root(residual,bracket)
            if fit.converged:
                new=body.copy()
                new[0]=fit.root
                return new,residual(fit.root)
        except (LinAlgError,ValueError):
            pass
    usable=[t for t in points if t[1] is not None]
    if usable:
        x,value=min(usable,key=lambda t:abs(t[1]))
        new=body.copy()
        new[0]=x
        return new,value
    return body,float("nan")


def evaluate(record,prior,base,laws,neutral,budget):
    design=m.make_design(record)
    sc=m.scenario(record,prior["foot_track_m"],prior["window_deg"],prior["theta_half_deg"])
    start=np.asarray(base["body_pose"])
    last=start[0]
    goal=np.asarray(prior["E1_search_diagnostic"]["candidate_body_pose"])
    tracks=m.lat.anchors(sc)
    rows=[]
    systems=[]
    for i in range(17):
        t=i/16.
        u=t*t*(3.-2.*t)
        body=(1.-u)*start+u*goal
        prediction=None
        if i:
            body,prediction=trim_x(design,sc,prior["topology"],body,last,tracks,laws,neutral,budget,i)
            if not np.isfinite(prediction):
                prediction=None
        state=detail.state(design,sc,body,tracks,detail.STANCE,prior["topology"],laws,neutral)
        targets=[(0,0,5.),(1,0,5.)] if i==0 else ([(0,0,0.)] if i==16 else [])
        status,sys,metrics=detail.solve_frame(state,design,("E","E"),targets,budget)
        data=dict(id=record["id"],pair_case=prior["pair_case"],old_template_index=prior["attempt"],
                  step=i,event=detail.EVENTS.get(i,"between_events"),time_s=float(detail.T0[i]),
                  status=status,pitch_balance_predictor_m=prediction,**detail.sample_metrics(state),**(metrics or {}))
        rows.append(data)
        if status!="pointwise_pass":
            break
        systems.append(sys)
        last=body[0]
    joint=None
    if len(systems)>1:
        lp,idx=detail.couple(systems,budget)
        joint=int(lp.status)
        if lp.success:
            for i,model in enumerate(systems):
                metric=m.result_metrics(model,lp.x[idx[i]:idx[i+1]])
                rows[i]["coupled_torques_Nm"]=metric["torques_Nm"]
                rows[i]["coupled_forces_N"]=metric["forces_N"]
    return dict(id=record["id"],pair_case=prior["pair_case"],old_template_index=prior["attempt"],
                baseline_pointwise_frames=prior["n_pointwise"],refit_pointwise_frames=len(systems),
                local_first_fail_frame=rows[-1]["step"] if rows[-1]["status"]!="pointwise_pass" else None,
                local_status=rows[-1]["status"],coupled_prefix_lp_status=joint,
                E1_reached=len(systems)==17 and joint==0),rows


def main():
    out=HERE/"R6-2_卸载局部补偿.json"
    if out.exists():
        raise SystemExit("existing refit artifacts")
    if (HERE/"R6-2_调用_详细卸载补偿.jsonl").exists():
        raise SystemExit("existing refit calls must be accounted before retry")
    original_calls,_=detail.detailed_calls()
    light=detail.read_jsonl(HERE/"R6-2_调用_轻筛.jsonl")
    budget=m.Budget("详细卸载补偿",min(512,14000-len(original_calls)),len(light)+len(original_calls))
    summary=detail.read_jsonl(HERE/"R6-2_详细实时摘要.jsonl")
    trace=detail.read_jsonl(HERE/"R6-2_详细实时逐帧.jsonl")
    start={(r["id"],r["pair_case"],r["attempt"]):r for r in trace if r["step"]==0 and r["status"]=="pointwise_pass"}
    info=load(HERE/"R6-2_详细候选输入.json")
    by_id={r["id"]:r for r in (*info["controls"],*info["historical"],*info["new"])}
    choices={}
    for r in summary:
        key=r["id"],r["pair_case"]
        if (not r.get("E1_search_diagnostic") or not r.get("n_pointwise") or
            (*key,r["attempt"]) not in start):
            continue
        old=choices.get(key)
        if old is None or (r["n_pointwise"],-r["terminal_search_merit"])>(old["n_pointwise"],-old["terminal_search_merit"]):
            choices[key]=r
    controls=[r for r in choices.values() if by_id[r["id"]]["stratum"]=="control"]
    near=[r for r in choices.values() if by_id[r["id"]]["stratum"]=="compact"]
    other=sorted((r for r in choices.values() if r not in controls and r not in near),
                 key=lambda r:(-r["n_pointwise"],r["terminal_search_merit"]))[:4]
    result=[]; trace_rows=[]
    laws,neutral=detail.setup()
    for r in controls+near+other:
        key=r["id"],r["pair_case"],r["attempt"]
        budget.select(f"{r['id']}/{r['pair_case']}/{r['attempt']}",34)
        try:
            data,rows=evaluate(by_id[r["id"]],r,start[key],laws,neutral,budget)
        except m.BudgetLimit:
            data=dict(id=r["id"],pair_case=r["pair_case"],local_status="refit_budget_limit")
            rows=[]
        result.append(data)
        trace_rows.extend(rows)
        if budget.count>=budget.maximum:
            break
    if trace_rows:
        write_csv("R6-2_卸载局部补偿逐帧.csv",list(detail.json_csv_rows(trace_rows)))
    dump(out.name,dict(tries=len(result),calls=budget.summary(),cases=result,scope="same E1 templates, only local fore-aft path correction"))
    print(dict(tries=len(result),calls=budget.count,E1_reached=sum(v.get("E1_reached",False) for v in result),
               max_frames=max((v.get("refit_pointwise_frames",0) for v in result),default=0)),flush=True)


if __name__=="__main__":
    main()