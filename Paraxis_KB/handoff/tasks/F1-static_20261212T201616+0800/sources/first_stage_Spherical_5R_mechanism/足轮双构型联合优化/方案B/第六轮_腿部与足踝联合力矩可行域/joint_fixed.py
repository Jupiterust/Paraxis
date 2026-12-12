"""Baseline replay, complete fixed grid, and joint signed ankle support samples."""
import argparse
from joint_core import *


def replay():
    results={}
    book=archive()
    ledger=Ledger("replay","读取历史与逐点回归")
    limits={"E0":11.16,"ground":100.,"air":100.,"partial":11.16}
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for name,z in book.items():
            st=prepared(z,des,sc,feet,law,neutral)
            metrics=fit_pressure(ledger,"baseline/"+name,st,des,law,cap=limits[name],
                          zero=name in ("ground","air"),objective="left" if name=="partial" else "peak",
                          min_initial=name=="E0",certificate=True)
            out=dict(pose=z["pose"],source=name,trial=metrics,
               archived_peak_Nm=z["peak_Nm"],archived_left_N=z["foot_load_N"][0][2])
            if metrics["accepted"]:
                check=fd_balance(st,metrics)
                out.update(virtual_work=check,error_Nm=metrics["peak_Nm"]-z["peak_Nm"],
                           error_unload_N=metrics["foot_load_N"][0][2]-z["foot_load_N"][0][2])
            results[name]=out
        for name in ("ground","air"):
            metrics=fit_pressure(ledger,"formal/"+name,prepared(book[name],des,sc,feet,law,neutral),des,law,
                                 zero=True)
            results[name]["at_11p16"]=metrics
    assert set(results)=={"E0","ground","air","partial"}
    maximum=0.
    passed=True
    for key,test in results.items():
        err=abs(test.get("error_Nm",1e3))
        if key=="partial":err=max(err,abs(test["error_unload_N"]))
        maximum=max(maximum,test.get("virtual_work",{}).get("max_virtual_work_difference_Nm",1e3))
        passed=passed and test["trial"]["accepted"] and err<3e-5 and (
            key not in ("ground","air") or test["at_11p16"]["status"]==2)
    passed=bool(passed and maximum<1.e-6)
    dump("阶段I回归与传力核对.json",dict(ok=passed,replays=results,maximum_FD_Nm=maximum))
    for key,r in results.items():
        print(key,r.get("error_Nm"),r["trial"]["status"],flush=True)
    if not passed:raise SystemExit("Documented baseline mismatch; other searches remain paused")


def ground_key(key):
    return key in ("ground","air")


def format_key(t):
    return "inf" if t is None else str(t)


def min_normal(result):
    return float(result["foot_load_N"][0][2]) if result.get("accepted") else None


def compact_metrics(x):
    keys=("status","accepted","solver_message","peak_Nm","critical_axis","torques_Nm",
          "foot_load_N","margins","geometry","ideal_on_foot_axis_Roll_Pitch_Yaw_Nm",
          "reaction_on_CPE_at_axes_Nm","CPE_on_foot_force_N","foot_on_CPE_force_at_E_N","foot_on_CPE_moment_at_E_Nm",
          "roll_abs_required_Nm","pitch_abs_required_Nm","official_over_Nm","force_error_N","moment_error_Nm",
          "foot_axis_balance_error_Nm","inequality_residual","variable_bound_residual","CoP_world_m",
          "peak_pressure_kPa","max_friction_utilization","motor_gravity_at_nominal_E_Nm","motor_foot_gravity_transfer_Nm",
          "motor_ground_force_at_E_Nm","motor_ground_couple_about_E_Nm","passive_residual_Nm","hardware")
    return {k:x[k] for k in keys if k in x}


def fixed_stage(total):
    assert read("阶段I回归与传力核对.json")["ok"]
    ledger=Ledger("scan" if total==15. else "mass","固定姿态网格" if total==15. else f"{total:g}kg网格")
    out="15kg固定力矩联合网格.jsonl" if total==15. else f"{total:g}kg固定力矩联合网格.jsonl"
    full=[(None,None)]+[(None,c) for c in PITCH[:-1]]+[(r,None) for r in ROLLS[:-1]]+[
            (r,c) for r in ROLLS[:-1] for c in PITCH[:-1]]
    grid=full if total==15. else [(None,None),(None,21.),(None,16.),(2.,21.),(5.,12.)]
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        book=archive()
        for name,z in book.items():
            st=prepared(z,des,sc,feet,law,neutral); posture=n.frame_data(st)
            mass=mass_items(st,des,total,"body_only")
            for cap in CAPS:
                known={}
                for r,pitch in grid:
                    key=f"{name}/{cap}/{format_key(r)}/{format_key(pitch)}"
                    loosened=[(a,b) for (a,b),q in known.items() if q.get("hard_infeasible") and
                            (a is None or r is not None and a>=r) and
                            (b is None or pitch is not None and b>=pitch)]
                    common=dict(case=name,pose=z["pose"],lift_m=z.get("lift_m",0.),total_kg=total,leg_cap=cap,
                            roll_cap=r,pitch_cap=pitch,pressure_model="finite sole grid; closed lower and upper assembly branch")
                    if loosened:
                        q=dict(common,disposition="pruned",status="nested_infeasibility",
                                inferred_from=loosened[0],hard_infeasible=True)
                    else:
                        # Only the air posture forbids the left foot from carrying nonzero load.
                        air=name=="air"
                        row=fit_pressure(ledger,key,st,des,law,cap=cap,total=total,zero=air,
                            abs_limits=(r,pitch),min_initial=name=="E0",
                            objective="peak" if air or name=="E0" else "left")
                        fn=min_normal(row)
                        q=dict(common,disposition="solved",hard_infeasible=row["status"]==2,
                            zero_left=fn is not None and fn<=1e-5 and name!="E0",
                            left_normal_N=fn,**compact_metrics(row))
                    known[r,pitch]=q
                    append(out,q)
            if total!=15.:
                append("定姿质量分布.jsonl",dict(case=name,pose=z["pose"],total_kg=total,**mass))
            print(total,name,"grid processed, calls",ledger.count,flush=True)


def projections():
    assert read("阶段I回归与传力核对.json")["ok"]
    ledger=Ledger("scan","定姿有符号联合支撑样点")
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for name,z in archive().items():
            st=prepared(z,des,sc,feet,law,neutral)
            for cap in (11.16,13.):
                for side in (0,1):
                    for idx in range(8):
                        angle=idx*np.pi/4.
                        direction=np.zeros(6)
                        direction[3*side:3*side+2]=[np.cos(angle),np.sin(angle)]
                        out=fit_pressure(ledger,f"support/{name}/{cap}/{side}/{idx}",st,des,law,cap=cap,
                           zero=name=="air",objective=-direction,min_initial=name=="E0")
                        moment=np.asarray(out.get("ideal_on_foot_axis_Roll_Pitch_Yaw_Nm",np.zeros((2,3))))
                        append("定姿有符号踝矩联合样点.jsonl",dict(case=name,leg_cap=cap,side=side,
                            direction_matrix=direction,support_Nm=float(direction@moment.ravel()) if out["accepted"] else None,
                            **compact_metrics(out)))
    print("support calls",ledger.count,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("mode",choices=("replay","grid","support"));ap.add_argument("--mass",type=float,default=15.)
    a=ap.parse_args()
    if a.mode=="replay":replay()
    elif a.mode=="support":projections()
    else:fixed_stage(a.mass)

