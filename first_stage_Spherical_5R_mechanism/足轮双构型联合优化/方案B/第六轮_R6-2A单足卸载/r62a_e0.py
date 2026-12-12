"""Recheck the approved E0 equality and actual passive pressure equilibrium."""
import numpy as np
from r62a_common import *


def old_diagnostic_initial():
    rows=csv_rows(OLD/"R6-2_卸载局部补偿逐帧.csv")
    import json
    x=next(r for r in rows if r["id"]=="C021" and r["pair_case"]=="fixed" and int(r["step"])==0)
    return np.asarray(json.loads(x["body_pose"]))


def measurements(st):
    hip=st["st"]["hip"]
    foot=st["stance"]
    normals=st["st"]["gg"]["norm"][0]
    dot=np.clip(normals[0]@normals[1],-1.,1.)
    return dict(hip_to_foot_xy_mm=1000.*(foot-hip)[:,:2],
                foot_height_mm=1000.*foot[:,2],hip_height_mm=1000.*hip[:,2],
                same_fore_aft_mm=1000.*(foot[1,0]-foot[0,0]),
                ball_track_mm=1000.*abs(hip[1,1]-hip[0,1]),
                foot_track_mm=1000.*abs(foot[1,1]-foot[0,1]),
                plane_parallel_angle_deg=float(np.rad2deg(np.arccos(abs(dot)))),
                plane_oriented_angle_deg=float(np.rad2deg(np.arccos(dot))),
                initial_theta_deg=st["theta_deg"])


def tightened_e0(numbers):
    vals=np.asarray(numbers["hip_to_foot_xy_mm"])
    return (max(abs(vals).ravel())<=.05 and
            abs(numbers["foot_track_mm"]-numbers["ball_track_mm"])<=.05 and
            abs(numbers["same_fore_aft_mm"])<=.05 and
            max(abs(np.asarray(numbers["hip_height_mm"])-800.))<=.05 and
            numbers["plane_parallel_angle_deg"]<=.0001 and
            max(abs(np.asarray(numbers["initial_theta_deg"])-90.).ravel())<=.0001)


def main():
    snapshot=metadata()
    dump("R62A_运行输入与预算.json",snapshot)
    budget=Ledger("main","E0")
    results=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for key,case in sources().items():
            design,sc,feet=from_case(case)
            for topo in TOPO:
                budget.select(f"{key}/{topo}/E0",budget.remaining_case(key,150))
                pose=old_diagnostic_initial() if case["diagnostic"] else np.r_[np.zeros(5),.8]
                st=pose_state(design,sc,feet,pose,topo,laws,neutral)
                status=strict_geometry(st)
                row=dict(case_id=key,topology=topo,diagnostic=case["diagnostic"],pose=pose.tolist(),geometry_status=status)
                if st is not None:
                    row.update(measurements(st))
                    row.update({k:v for k,v in pose_data(st).items() if k!="body_pose"})
                    if not case["diagnostic"] and not tightened_e0(row):
                        status="aligned_start_equalities"
                row["geometry_status"]=status
                row["E0_pass"]=False
                if not status:
                    system=base_system(st,design,targets=[(0,0,5.),(1,0,5.)])
                    if system is not None:
                        fit=lp(system,budget)
                        meters=stable_solution(system,fit)
                        row.update(solution_status=int(fit.status),solver_message=str(fit.message))
                        if meters is not None:
                            row.update(meters,E0_pass=True)
                    else:
                        row["geometry_status"]="pressure_matrix"
                results.append(row)
                print(key,topo,row["E0_pass"],row["geometry_status"],row.get("solution_status"),row.get("peak_Nm"),flush=True)
    dump("R62A_E0验收.json",results)
    table("R62A_E0验收.csv",results)


if __name__=="__main__":
    main()