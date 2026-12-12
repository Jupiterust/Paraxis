"""Confirm the lowest-absolute sampled ideal Pitch setting in each clearance grade."""
from center_wheel import *


def run():
    v=best_cases(data())
    grid=n.readl(HERE/"D收纳角度代理网格.jsonl")
    proof=[]
    log=Ledger("compat","20及39毫米起始角独立复算")
    with n.free_roll_model():
        for x in grid:
            ds,sc,feet,law,nt=case_setup(v[x["id"]]["config"])
            candidates=flat_geometry_roots(ds,sc,law,nt)
            st=next(q["s"] for q in candidates if q["root"]==x["wheel_root"])
            for grade in (20,39):
                robust=1000*np.linalg.norm([.0025,.0025,.002])
                found=[w for w in x["evaluated"] if w[1]>=grade and w[2]>=robust]
                if not found:
                    proof.append(dict(id=x["id"],root=x["wheel_root"],target_mm=grade,status="no_safe_sample"))
                    continue
                g=min(found,key=lambda q:(abs(q[3]),-q[2]))
                cand=reconstruct_state(st,ds,g[3])
                fit=case_load(log,f"{x['id']}/{grade}",cand,ds,law,basis="highs-ds")
                proof.append(dict(id=x["id"],root=x["wheel_root"],target_mm=grade,intrinsic_pitch_deg=g[3],
                   lifted_sole_each_mm=cand["pressure_lowest_m"]*1000,
                   plate_wheel_certified_proxy_lower_mm=g[2]-robust,
                   angle_from_horizontal_foot_pose_deg=g[3]-np.rad2deg(st["angles"][:,1]),
                   status=fit["status"],result=fit))
    dump("D分级收纳最低采样角与配载.json",proof)
    print("D clearance calls",log.count,[(x["id"],x["target_mm"],x.get("intrinsic_pitch_deg"),x["status"]) for x in proof])


if __name__=="__main__":run()

