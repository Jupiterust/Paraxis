"""Algebraic closure and geometry check of all published diagnostic samples."""
import numpy as np
from hp_load import OUT, WHEEL, u, n, read, preflight, wheel_state, csv_out
import jm_handoff as jm

def compare_near(a,b):
    return float(np.max(abs(np.asarray(a)-b)))

def foot_row(f,cfg,bd):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    if st is None:
        raise ValueError(f["key"])
    ref=f["exchange"]
    actual=jm.rigid(st)
    errors=[[] for _ in range(4)]
    for side in "LR":
        v,w=actual[side],ref["actual"][side]
        errors[0].append(compare_near(v["joints_world_m"]["E"],w["joints_world_m"]["E"])*1000)
        errors[1].append(compare_near(v["footplate"]["origin_world_m"],w["footplate"]["origin_world_m"])*1000)
        errors[2].append(compare_near(v["footplate"]["R_world_from_local"],w["footplate"]["R_world_from_local"]))
        errors[3].extend(compare_near(v["joints_world_m"][k],w["joints_world_m"][k])*1000 for k in ("C","D","P","W","A"))
    assert max(errors[0]+errors[1]+errors[3])<1.e-4 and max(errors[2])<1.e-8
    b=st["pressure_lowest_m"]*1000
    assert max(abs(st["orientation"][:,:,2]-[0,0,1]).ravel())<1.e-8
    assert abs(st["closure_m"])<=u.VOLUMES["position_m"] and min(st["wheel_gaps"].ravel())>u.VOLUMES["position_m"]
    expected=np.zeros(2)
    expected[1-u.support(f["side"])]=f["lift_m"]*1000.
    assert compare_near(expected,b)<1.e-4
    ankle_st=compare_near(np.rad2deg(st["angles"]),ref["paired_ankle_local_deg"])
    active_st=compare_near(st["motor_deg"],ref["active_relative_deg"])
    assert ankle_st<1.e-6 and active_st<1.e-6
    return dict(frame_id=f["key"], path_id=ref["path_id"], mode=ref["contact_mode"],
        local_closure_mm=1000.*float(st["closure_m"]), E_world_mm=(1000.*st["E"]).tolist(),
        E_delta_mm=max(errors[0]), plate_position_delta_mm=max(errors[1]), plate_orientation_delta=max(errors[2]),
        C_D_P_W_A_delta_mm=max(errors[3]), ankle_angles_delta_deg=ankle_st, active_angles_delta_deg=active_st,
        plate_floor_L_R_mm=b.tolist(),min_WA_floor_mm=float(min(st["wheel_gaps"].ravel())*1000))

def main():
    H,pri,tail=preflight()
    cfg,bd=u.setup()
    entries=[foot_row(f,cfg,bd) for f in pri+tail]
    st,ref=wheel_state(cfg,bd,H)
    entries.append(dict(frame_id=WHEEL,path_id=WHEEL.rsplit("/",1)[0],mode="四轮孤立定姿",
                         local_closure_mm=1000.*float(st["closure_m"]),E_world_mm=(1000.*st["E"]).tolist(),
                         E_delta_mm=max(compare_near(st["E"][i],ref["actual"][s]["joints_world_m"]["E"])*1000 for i,s in enumerate("LR")),
                         plate_position_delta_mm=max(compare_near(st["stance"][i],ref["actual"][s]["footplate"]["origin_world_m"])*1000 for i,s in enumerate("LR")),
                         plate_orientation_delta=max(compare_near(st["orientation"][i],ref["actual"][s]["footplate"]["R_world_from_local"]) for i,s in enumerate("LR")),
                         C_D_P_W_A_delta_mm=max(compare_near(st["st"]["xyz"][i,j],ref["actual"][s]["joints_world_m"][k])*1000
                            for i,s in enumerate("LR") for j,k in enumerate(("C","D","P","E","W","A")) if k!="E"),
                         ankle_angles_delta_deg=compare_near(np.rad2deg(st["angles"]),ref["local_ankle_deg"]),
                         active_angles_delta_deg=compare_near(st["motor_deg"],ref["active_relative_deg"]),
                         plate_floor_L_R_mm=(1000.*st["pressure_lowest_m"]).tolist(),min_WA_floor_mm=float(min(st["wheel_gaps"].ravel())*1000)))
    csv_out("同帧闭环与水平姿态回归.csv",entries)
    out={k:max(abs(f[k]) for f in entries) for k in ("local_closure_mm","E_delta_mm","plate_position_delta_mm",
                     "plate_orientation_delta","C_D_P_W_A_delta_mm","ankle_angles_delta_deg","active_angles_delta_deg")}
    print(len(entries),out)

if __name__=="__main__":
    with n.free_roll_model():
        main()

