"""Repeat the constant 450 mm boundary and sample identical ankle stow angles."""
from grid_core import *


def solve_pose(ledger,key,des,law,start,angle):
    cur=cw.reconstruct_state(start,des,angle)
    proxy=cw.geometric_proxy(cur,des)
    val=cw.case_load(ledger,key,cur,des,law,basis="highs-ds")
    return cur,proxy,val


def run():
    plan=read("代表点及诊断初值登记.json");configs=config_map()
    archive=n.read_json(PRE/"D分级收纳最低采样角与配载.json")
    reference={x["target_mm"]:x for x in archive if x["id"]=="组合1"}
    wheel=Ledger("compat","450及两级收纳")
    audit=[]
    with n.free_roll_model():
        for key in plan["ids"]:
            cfg=configs[key]
            setup=c.case_setup(cfg)
            des,sc,feet,law,nt=setup
            roots=cw.flat_geometry_roots(des,sc,law,nt)
            if not roots:
                append("450轮式收纳与四轮见证.jsonl",dict(id=key,status="no_horizontal_root"))
                continue
            for root in roots:
                start=root["s"];base_ang=np.rad2deg(start["angles"][:,1])
                tag=f"{key}/{root['root']}"
                q,c0,f0=solve_pose(wheel,tag+"/horizontal",des,law,start,None)
                h0=dict(id=key,root=root["root"],mode="horizontal_plate",status=f0["status"],pose=q["body"],
                    intrinsic_pitch_deg=base_ang,proxy=c0,static=f0)
                append("450轮式收纳与四轮见证.jsonl",h0)
                fixtures=[]
                for angle in np.arange(-100.,101.,2.):
                    test=cw.reconstruct_state(start,des,float(angle))
                    cv=np.asarray([cw.clearances(test,des,x)["guaranteed_proxy_lower_mm"] for x in range(2)])
                    z=test["pressure_lowest_m"]*1000.
                    fixtures.append(dict(angle=angle,z=z,min_plate_bound_mm=float(cv.min())))
                append("轮式Pitch等步距扫描.jsonl",dict(id=key,root=root["root"],fixtures=fixtures))
                for grade in (20,39):
                    keep=[x for x in fixtures if min(x["z"])>=grade and x["min_plate_bound_mm"]>=0.]
                    if not keep:
                        alternatives=[x for x in fixtures if x["min_plate_bound_mm"]>=0.]
                        best=max(alternatives,key=lambda x:min(x["z"]),default=None)
                        append("450轮式收纳与四轮见证.jsonl",dict(id=key,root=root["root"],grade=grade,
                            status="no_admissible_pitch_sample",best=best,
                            gap_mm=grade-min(best["z"]) if best else None))
                        continue
                    ordered=sorted(keep,key=lambda q:(abs(q["angle"]),-q["min_plate_bound_mm"]))
                    for row in ordered[:3]:
                        chosen=row["angle"]
                        kin,proxy,load=solve_pose(wheel,f"{tag}/{grade}/{chosen:g}",des,law,start,chosen)
                        relative=chosen-base_ang
                        fixture=dict(id=key,root=root["root"],grade=grade,mode="ideal_pitch_hold",
                            status=load["status"],found=load["accepted"],pose=kin["body"],pitch_deg=chosen,
                            delta_from_level_deg=relative,proxy=proxy,static=load,first_geometric_pitch_deg=ordered[0]["angle"],
                            candidate_order="least absolute angle in 2 degree zero-centered scan with conservative envelope")
                        append("450轮式收纳与四轮见证.jsonl",fixture)
                        if load["accepted"]:
                            if key==MID:
                                z=reference[grade]
                                target=z["angle_from_horizontal_foot_pose_deg"]
                                audit.append(dict(grade=grade,pitch_delta=chosen-z["intrinsic_pitch_deg"],
                                    angle_change_delta=np.asarray(relative)-target,
                                    level_plate_wheel_proxy_mm=c0["min_sole_proxy_mm"],
                                    closed=abs(chosen-z["intrinsic_pitch_deg"])<1e-9 and abs(np.asarray(relative)-target).max()<1e-6
                                    and abs(c0["min_sole_proxy_mm"]+10.182097707231122)<1e-6))
                            break
                print(key,root["root"],base_ang,c0["min_sole_proxy_mm"],flush=True)
    store("组合1轮式归档复核.json",dict(checks=audit,matched=len(audit)==2 and all(z["closed"] for z in audit)))
    print("compat calls in wheel package",wheel.count,flush=True)


if __name__=="__main__":run()

