"""Replay all dated evidence and compare the six concepts at common poses."""
import argparse
from real_contact import *


def route_frames(z):
    p=effective(z)
    for tag in ("_65点解析续接复核.json","_局部离地加密解析续接.json"):
        for r in read(PRE/(z["id"]+tag)):
            if r["accepted"]:
                item=dict(r["row"],stage="lift_extra" if "离地" in tag else "C65_extra",node=2*r["index"]+1,
                          s=sum(r["interval"])/2.,path_id=z["id"],side=z["side"])
                p.append(item)
    return p


def sample_frames(z):
    b=z["B"]
    l=z["L"]
    return [("E0",b[0]),("B4",b[4]),("B8",b[8]),("B12",b[12]),("B15",b[15]),
                     ("E1",b[16]),("lift0",l[0]),("lift1",l[1]),("lift8",l[8])]


def replay():
    routes=final_paths()
    if not (HERE/"项目签批_冻结候选与运行登记.json").exists():
        register(routes)
    cfg,bundle=u.setup()
    log=Ledger("replay","历史全样点及新质量传力")
    full=[]
    checks=[]
    for side,z in routes.items():
        valid=[]
        for frame in route_frames(z):
            row=evaluate(log,cfg,bundle,frame,label="archived exact vector",validate_given=frame["pressure_grid_N"])
            dt=float(np.max(abs(np.asarray(row["net_legs_Nm"])-frame["torques_Nm"])))
            da=float(np.max(abs(np.asarray(row["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])-
                                                frame["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])))
            valid.append(row["accepted"] and max(dt,da)<1.e-7)
            full.append(dict(side=side,node=frame["node"],stage=frame["stage"],s=frame["s"],passed=valid[-1],
                prior_leg=frame["peak_Nm"],leg_max_delta=dt,ankle_max_delta=da,max_pitch_Nm=max(abs(row["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"][:,1])),
                max_leg_Nm=row["peak_Nm"],foot_force_N=row["foot_load_N"],margins=row["margins"]))
        assert all(valid)
        for key,f in [x for x in sample_frames(z) if x[0] in ("E0","B8","E1","lift8")]:
            row=evaluate(log,cfg,bundle,f,label=f"independent/{side}/{key}",reference=np.asarray(f["pressure_grid_N"]))
            assert row["accepted"]
            checks.append(dict(event=key,fit=short(row)))
        print("I replay",side,len(valid),max(v["max_pitch_Nm"] for v in full if v["side"]==side),flush=True)
    for key in specs():
        for side,z in routes.items():
            st=u.state(cfg,bundle,side,z["B"][-1]["pose"])
            st1,hw=local_state(st,key)
            ar=independent_added_power(st1,hw,law(st1,key),key)
            err=max(ar["motor_error_Nm"],ar["ankle_axis_error_Nm"],abs(ar["passive_potential_delta_Nm"]).max())
            assert err<1.e-6,ar
            checks.append(dict(candidate=key["id"],side=side,zero_frame="B16",error=err,reaction=ar,hardware=hw))
    prior=read(PRE/"约束诊断及同角联合力矩可行集.json")
    failed=[]
    for side,z in routes.items():
        p=PRE/(z["id"]+"_局部离地加密试案_follow_target.json")
        for q in read(p):
            if not q["accepted"]:
                row=q["row"]
                failed.append(dict(side=side,midpoint=q["index"],record=p,original_issue=q["issue"],
                    continuous_excess_Nm=-row["margins"]["continuous_motor_Nm"]))
    dump("I_理想路径及质量反作用复算.json",dict(passed=True,replayed=full,independent=checks,previous_failed_lift=failed,
        input_failure_tags_retained=prior["direct_lift"]))
    print("I completed",log.count,flush=True)


def margin_delta(a,b):
    if not a.get("margins") or not b.get("margins"):
        return None
    return {k:b["margins"][k]-v for k,v in a["margins"].items()
            if k in b["margins"] and v is not None and b["margins"][k] is not None}


def same_pose_reason(spec,row,previous_row):
    if row["accepted"]:
        return "pass"
    if row.get("geometry_margins"):
        return row["issue"]
    diag=row.get("analytic_single_support")
    if diag:
        reasons=[key for key in ("leg_gap_Nm","net_pitch_gap_Nm","passive_excess_Nm","combination_excess")
                 if diag.get(key) is not None and diag[key]>1.e-7]
        if reasons:
            return "+".join(reasons)
    if previous_row and previous_row["accepted"] and row["layer"]=="actual":
        return "mechanism_or_capacity_with_reallocation"
    return "contact_and_torque_joint_feasibility"


def fixed():
    assert read("I_理想路径及质量反作用复算.json")["passed"]
    routes=final_paths()
    cfg,bundle=u.setup()
    lp=Ledger("fixed","同帧三层配对")
    ref={}
    for side,z in routes.items():
        for key,frame in sample_frames(z):
            if key=="lift0":
                ref[(side,key)]=ref[(side,"E1")]
                continue
            row=evaluate(lp,cfg,bundle,frame,reference=None,label=f"ideal/{side}/{key}")
            assert row["accepted"]
            ref[(side,key)]=row
    out=[]
    for spec in specs():
        count=lp.count
        for side,z in routes.items():
            cache={}
            for lab,f in sample_frames(z):
                if lab=="lift0":
                    a,b=cache["E1"]
                else:
                    a,b=[evaluate(lp,cfg,bundle,f,spec,layer,label=f"{spec['id']}/{side}/{lab}/{layer}")
                         for layer in ("mass","actual")]
                    cache[lab]=a,b
                i=ref[side,lab]
                R=dict(candidate=spec["id"],family=spec["family"],side=side,event=lab,
                      path_id=z["id"],stage=f["stage"], node=f["node"],s=f["s"],
                      lift_m=f["lift_m"],pose=f["pose"], zero=f["zero"],
                      ideal=short(i), mass_model=short(a), actual=short(b),
                      added_mass_shift=margin_delta(i,a),mechanism_shift=margin_delta(a,b),
                      mass_diagnosis=same_pose_reason(spec,a,i), actual_diagnosis=same_pose_reason(spec,b,a))
                out.append(R)
                emit("II_同姿态三层逐案.jsonl",R)
        assert lp.count-count<=44
        print("II",spec["id"],[(stage,sum(x["actual"]["accepted"] for x in out if (x["candidate"],x["event"])==(spec["id"],stage)))
                    for stage in ("E0","B8","B15","E1","lift8")],lp.count,flush=True)
    dump("II_共同帧索引.json",{key:[nm for nm,_ in sample_frames(z)] for key,z in routes.items()})


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("phase",choices=["replay","fixed"])
    with n.free_roll_model():
        {"replay":replay,"fixed":fixed}[p.parse_args().phase]()

