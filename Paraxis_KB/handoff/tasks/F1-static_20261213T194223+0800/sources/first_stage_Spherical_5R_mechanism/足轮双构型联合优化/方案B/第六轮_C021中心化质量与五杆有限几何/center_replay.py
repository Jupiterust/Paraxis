"""Stage A: reassemble the known C021 load cases and validate motor-center mapping."""
from center_core import *


def geometry_checks(st,des):
    q=st["st"]
    v=q["xyz"]; C,D,P,E,W,A=np.moveaxis(v,1,0)
    normal=q["gg"]["norm"][0]
    Oc=q["hip"]
    vx=(E-C)/des.lengths[2]
    target_W=C+des.wheel_ratio*(E-C)
    target_A=C+des.caster_offset[0]*vx+des.caster_offset[1]*np.cross(normal,vx)
    residuals=np.c_[np.linalg.norm(C-Oc,axis=1)-des.lengths[0],
                    np.linalg.norm(D-Oc,axis=1)-des.lengths[1],
                    np.linalg.norm(E-C,axis=1)-des.lengths[2],
                    np.linalg.norm(P-D,axis=1)-des.lengths[3],
                    np.linalg.norm(P-(C+des.row[4]*(E-C)),axis=1)]
    return dict(wheel_W_expected_m=target_W,wheel_A_expected_m=target_A,
                max_wheel_formula_mm=float(1000*max(abs(W-target_W).max(),abs(A-target_A).max())),
                signed_leg_normal=normal,forward_hinge_branch=int(des.branch),
                dimensions_residual_mm=1000.*residuals,
                max_rod_residual_mm=float(1000*abs(residuals).max()))


def mirror(stR,stL):
    p0=n.frame_data(stR);p1=n.frame_data(stL)
    v0=np.asarray(p0["centers_C_D_P_E_W_A_m"]);v1=np.asarray(p1["centers_C_D_P_E_W_A_m"])
    q0=np.asarray(p0["motor_angles_deg"]).ravel();q1=np.asarray(p1["motor_angles_deg"]).ravel()
    return dict(point_center_difference_mm=float(abs(v0[::-1]@MIRROR-v1).max()*1000.),
                active_after_LR_and_group_exchange_deg=float(abs(q0[MOTOR_PERM]-q1).max()),
                signed_phase_prediction_deg=q0[MOTOR_PERM],
                full_check_axes_L_R=np.asarray(stL["axes"]),
                cog_difference_mm=float(abs(stR["st"]["cg"]@MIRROR-stL["st"]["cg"]).max()*1000.))


def run():
    log=Ledger("replay","旧新同帧与轴向映射")
    reg=read("执行登记与输入指纹.json")
    cfg=reg["configurations"][0]
    rows=[]
    originals=j.archive()
    with n.free_roll_model():
        des,sc,feet,law,nt=case_setup(cfg)
        for key,e in reg["seeds"].items():
            states={}
            lift=e["lift"]
            leg_cap=CAP if key in ("E0","partial") else 100.
            zero=key not in ("E0","partial")
            for lay in ("legacy","center"):
                st=pose_at(cfg,des,sc,feet,law,nt,e["pose"],lift=lift,layout=lay)
                a=assess(log,key+"/"+lay,st,des,law,lift=lift,zero=zero,cap=leg_cap,min_initial=key=="E0",
                         objective="left" if key=="partial" else "peak",certificate=True,use_legacy=lay=="legacy")
                check=geometry_checks(st,des)
                pred=compare_power(st,a) if a["accepted"] else None
                states[lay]=dict(outcome=a,closure=check,independent_virtual_work=pred)
            center=pose_at(cfg,des,sc,feet,law,nt,e["pose"],lift=lift)
            mirrored=pose_at(cfg,des,sc,feet,law,nt,np.asarray(e["pose"])*BODY_MIRROR,side="L",lift=lift)
            reflected=assess(log,key+"/center_mirror",mirrored,des,law,side="L",lift=lift,zero=zero,cap=leg_cap,
                         min_initial=key=="E0",objective="left" if key=="partial" else "peak",certificate=True)
            origin=n.frame_data(center)["centers_C_D_P_E_W_A_m"]
            source=originals.get(key)
            if source is None:
                src0=n.read_json(PR/"独立复核与关口.json")["checks"]
                source=next(q["result"] for q in src0 if q.get("selection",{}).get("id")=="R2_0")
            target=source["geometry"]["centers_C_D_P_E_W_A_m"]
            legacy=states["legacy"]["outcome"]
            modern=states["center"]["outcome"]
            moves=dict(archived_peak_Nm=source["peak_Nm"],archived_left_normal_N=source["foot_load_N"][0][2],
                       replay_peak_delta_Nm=legacy.get("peak_Nm",1e6)-source["peak_Nm"],
                       replay_residual_delta_N=legacy.get("unload_normal_N",1e6)-source["foot_load_N"][0][2],
                       coordinate_source_replay_error_mm=float(abs(np.asarray(origin)-target).max()*1000.))
            if legacy["accepted"] and modern["accepted"]:
                moves.update(new_minus_old_peak_Nm=modern["peak_Nm"]-legacy["peak_Nm"],
                      new_minus_old_remaining_N=modern["unload_normal_N"]-legacy["unload_normal_N"],
                      new_minus_old_cg_m=np.asarray(modern["cg_m"])-legacy["cg_m"],
                      first_moment_delta_kgm=np.asarray(modern["mass_model"]["first_moment_kgm"])-legacy["mass_model"]["first_moment_kgm"])
            mir=mirror(center,mirrored)
            if modern["accepted"] and reflected["accepted"]:
                mir.update(peak_difference_Nm=modern["peak_Nm"]-reflected["peak_Nm"],
                           normal_difference_N=modern["unload_normal_N"]-reflected["unload_normal_N"])
            rows.append(dict(case=key,pose=e["pose"],diff=moves,pair=states,mirror=mir,mirrored_result=reflected))
            print(key,legacy["status"],modern["status"],reflected["status"],moves,mir["active_after_LR_and_group_exchange_deg"],flush=True)
    passed=all(all(x["pair"][a]["outcome"]["accepted"] and
        x["pair"][a]["independent_virtual_work"]["combined_peak_error_Nm"]<1e-6 for a in ("legacy","center")) and
        x["mirrored_result"]["accepted"] and abs(x["diff"]["replay_peak_delta_Nm"])<5e-4
        and abs(x["diff"]["replay_residual_delta_N"])<5e-4
        and x["diff"]["coordinate_source_replay_error_mm"]<.05 and
        max(abs(np.asarray(x["diff"]["first_moment_delta_kgm"])))<1e-10 and
        x["mirror"]["point_center_difference_mm"]<.05 and x["mirror"]["active_after_LR_and_group_exchange_deg"]<.001
        for x in rows)
    dump("A关口成对回归.json",dict(passed=passed,cases=rows,
         evidence="CAD origins, local centroid and oriented mounting interfaces mapped independently; equal weighted symmetric offsets"))
    tab("A新旧回归差异.csv",[dict(case=z["case"],**z["diff"],**z["mirror"]) for z in rows])
    if not passed:raise SystemExit("Stage A failed; geometry scan remains stopped.")


if __name__=="__main__":run()

