"""Algebraic cross-checks for mirror conventions and lack of dual-angle matches."""
from itertools import combinations
from unload_model import *
from unload_verify import check_given
from unload_diagnostics import final_paths, effective


def main():
    cfg,bundle=setup()
    results=final_paths()
    probes=[]
    for side,route in results.items():
        other="L" if side=="R" else "R"
        for frame in [route["C"][i] for i in (0,8,16,24,32)]+[route["L"][-1]]:
            reflected_pose=np.asarray(frame["pose"])*MIRROR
            ref=mirrored_grid(np.asarray(frame["pressure_grid_N"]))
            proof=check_given(cfg,bundle,other,reflected_pose,"mirrored original allocation",ref,
                zero=frame["zero"],lift=frame["lift_m"])
            ang=np.asarray(frame["state"]["angles_deg"])[::-1]*[-1.,1.,-1.] - proof["state"]["angles_deg"]
            w=np.asarray(frame["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[::-1]*[-1.,1.,-1.] - proof["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]
            motor=np.asarray(frame["torques_Nm"])[C_MOTOR_PERM]-proof["torques_Nm"]
            ground=np.asarray(frame["foot_load_N"])[::-1]*[1.,-1.,1.]-proof["foot_load_N"]
            consistent=max(abs(w).max(),abs(motor).max(),abs(ground).max(),abs(ang).max())<1.e-5
            probes.append(dict(path=route["id"],original_support=side,mirrored_support=other,stage=frame["stage"],
                node=frame["node"],angle_deg=ang,signed_ankle_torque_Nm=w,signed_motor_torque_Nm=motor,
                ground_force_N=ground,mirrored_pose=reflected_pose,mirrored_axis_origin_m=proof["state"]["ankle_origins_m"],
                mirrored_axis_direction=proof["state"]["ankle_axes_world"],
                virtual_work_error=proof["virtual_work"]["combined_peak_error_Nm"],
                passed=consistent and proof["accepted"]))
    frames=read("沿途足踝与接触配对样本.json")
    close=[]
    for a,b in combinations(frames,2):
        if abs(a["normal_N"]-b["normal_N"])<PAIR_LOAD_DIFF_N:
            continue
        diff=abs(np.asarray(a["angles_deg"])[:2]-b["angles_deg"][:2])
        close.append(dict(A=a,B=b,angle_absdiff_Roll_Pitch_deg=diff,angle_Linf_deg=max(diff),
                          force_delta_N=b["normal_N"]-a["normal_N"],
                          signed_moment_delta_Nm=np.asarray(b["torque_Nm"])-a["torque_Nm"]))
    near=min(close,key=lambda v:v["angle_Linf_deg"])
    axes={}
    for side,r in results.items():
        data=effective(r)
        for name,k in (("C65", "_65点解析续接复核.json"),("lift17", "_局部离地加密解析续接.json")):
            data.extend([z["row"] for z in read(r["id"]+k) if z["accepted"]])
        values=np.array([f["state"]["angles_deg"] for f in data])
        axes[side]=dict(min_signed_deg=values.min(axis=0),max_signed_deg=values.max(axis=0),
                        max_abs_deg=abs(values).max(axis=0))
    dump("镜像轴序独立复核及最近角配对.json",dict(
        convention=dict(world_force_xyz=[1.,-1.,1.],local_Roll_Pitch_Yaw=[-1.,1.,-1.],
                        drive_axis_permutation_zero_based=C_MOTOR_PERM,body_coordinate_multiplier=MIRROR),
        mirrors=probes,nearest_pair_at_minimum_normal_difference=near,angles_by_path=axes))
    print("audit",sum(p["passed"] for p in probes),len(probes),near["angle_Linf_deg"],axes,flush=True)
    assert all(p["passed"] for p in probes)


if __name__=="__main__":
    with n.free_roll_model():
        main()

