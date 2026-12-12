"""Selected stable concept evidence plus same-pose passive-constraint attribution."""
from joint_core import *
from joint_concepts import passive_law,combined_margin
from joint_verify import compare_power,specs_for


def main():
    ledger=Ledger("verify","减重概念与被动残差")
    raw=n.readl(HERE/"四类足踝同参数验收逐案.jsonl")
    out=[]
    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for total,cap in ((15.,13.),(13.,11.16)):
            pool=[z for z in raw if z["concept"]=="AA2" and z["contact_zero_required"] and z["model_pass"] and
                  (z["total_kg"],z["leg_cap"])==(total,cap)]
            for z in sorted(pool,key=lambda r:r["peak_Nm"]):
                st=prepared(z,des,sc,feet,law,neutral)
                spec,model=specs_for(z["concept"])
                check=fit_pressure(ledger,f"{total:g}/{z['stage']}/AA2",st,des,law,total=total,cap=cap,
                      zero=True,abs_limits=spec["cap"],concept=spec,passive=passive_law(st,spec,model),
                      basis="highs-ds",certificate=True)
                fd=compare_power(st,check) if check["accepted"] else None
                lim=combined_margin(check,spec)
                valid=bool(fd and fd["combined_peak_error_Nm"]<1e-6 and lim>=-1e-7)
                out.append(dict(concept="AA2",stage=z["stage"],total_kg=total,leg_cap=cap,lift_m=z["lift_m"],
                                result=check,independent_pass=valid,combined_axis_margin=lim,fd=fd))
        reasons=[]
        for key in ("P1","P2","AP1","AP2","AR1","AR2"):
            spec,model=specs_for(key)
            z=next(z for z in raw if z["concept"]==key and z["total_kg"]==13. and
                   z["leg_cap"]==11.16 and z["stage"]=="mass_refined")
            st=prepared(z,des,sc,feet,law,neutral)
            ps=passive_law(st,spec,model)
            all_free=fit_pressure(ledger,key+"/same_pose_ideal_axes",st,des,law,total=13.,cap=11.16,
                                 zero=True,concept=spec,basis="highs-ds",certificate=True)
            if all_free["accepted"]:
                need=np.asarray(all_free["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,:2]
                deviation=[[None if val is None else float(need[i,j]-val) for j,val in enumerate(u)]
                            for i,u in enumerate(ps["torque"])]
            else:deviation=None
            reasons.append(dict(concept=key,stage=z["stage"],trial_original_status=z["status"],
                   criteria="identical pose, hardware mass and leg limit; all ankle laws relaxed for diagnostic",
                   same_pose_ideal=all_free,passive_requested_Nm=ps["torque"],signed_deficit_Nm=deviation))
    dump("概念诊断端点与被动轴残差.json",dict(dual_axis_independent=out,local_passive_fixed_comparison=reasons))
    print("supplementary",ledger.count,[(v["total_kg"],v["stage"],v["result"].get("peak_Nm"),v["independent_pass"]) for v in out],flush=True)


if __name__=="__main__":
    main()

