"""Check interval continuity on failed-route prefixes and compare passive laws."""
from itertools import combinations
from real_path import *


def summary_candidate(f):
    node=f["node"]
    return dict(node=node,stage=f["stage"],side=f["side"],s=f["s"],accepted=f["accepted"],limits=f.get("margins"),
                issue=f.get("issue"),pose=f["pose"],candidate=f["candidate"])


def path_prefix():
    cfg,bundle=u.setup()
    routes=final_paths()
    lp=Ledger("review","未晋选路径前缀接续校验")
    out={}
    for spec in specs():
        key=spec["id"]
        for mode in ("归档路径","局部重选"):
            for side,z in routes.items():
                have=HERE/f"{key}_{side}_{mode}逐帧.json"
                if not have.is_file():
                    continue
                rs=read(have)["main"]
                kept=[p for p in rs if p["accepted"]]
                result=[]
                begin=lp.count
                for i,(lo,hi) in enumerate(zip(kept,kept[1:])):
                    if lp.count>=min(lp.limit,80) or lp.count-begin>=12:
                        break
                    frame=z["C"][2*i+1]
                    if mode=="局部重选" and (lo.get("local_optimizer") or hi.get("local_optimizer")):
                        frame=dict(frame,pose=(np.asarray(lo["pose"])+hi["pose"])*.5)
                    ck=probe_mid(lp,cfg,bundle,spec,frame,lo,hi,.5,f"{key}/{side}/{mode}/prefix_mid/{i}")
                    if ck["accepted"]:
                        a,da=neighbors(rs[0],lo,ck)
                        b,db=neighbors(rs[0],ck,hi)
                        if not a or not b:
                            ck.update(accepted=False,issue="handoff_geometry")
                        ck["edge_differences"]=dict(previous_to_mid=da,mid_to_next=db)
                    result.append(dict(from_node=i,to_node=i+1,mid=ck))
                    if not ck["accepted"]:
                        break
                all_rows=[r["mid"] for r in result]
                passed=all(r["accepted"] for r in all_rows) and len(result)==len(kept)-1
                through=sum(r["accepted"] for r in all_rows) if kept else None
                k=f"{key}/{mode}/{side}"
                out[k]=dict(candidate=key,mode=mode,side=side,main_isolated_node_count=len(kept),
                            checked_to_node=through,checked_complete_prefix=passed,finite_interior_count=len(result),
                            first_midpoint_issue=next((c["issue"] for c in all_rows if not c["accepted"]),None),
                            omitted_interval_count=max(0,len(kept)-1-len(result)),rows=result)
    dump("未晋选路径前缀区间回读.json",out)
    print("prefix independent",lp.count,flush=True)


def pair_examples():
    out={}
    thr=np.asarray([.5,.5])
    for spec in specs():
        key=spec["id"]
        paths={}
        frames=[]
        for side in SIDES:
            q=HERE/f"{key}_{side}_局部重选逐帧.json"
            p=q if q.is_file() else HERE/f"{key}_{side}_归档路径逐帧.json"
            a=read(p)
            if not a["main"][0]["accepted"]:
                continue
            for frame in a["main"]+a["lift"][1:]:
                if not frame["accepted"]:
                    break
                for j in (0,1):
                    sign=SIGN3[j]
                    f=frame["foot_load_N"][j]
                    arr=np.asarray(frame["state"]["angles_deg"])[j]*sign
                    use=np.asarray(frame["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[j]*sign
                    demand=dict(side=side,path=a["summary"]["new_path_id"],stage=frame["stage"],node=frame["node"],
                         leg=("L","R")[j],load_N=f[2],mirror_angles_deg=arr,torque_Nm=use,
                         passive_Nm=np.asarray(frame["ankle_passive_output_Nm"])[j]*sign[:2],
                         passive_balance_Nm=np.asarray(frame["signed_balance_residual_Nm"])[j]*sign[:2],
                         ankle_contacts="load" if f[2]>1.e-7 else "zero")
                    frames.append(demand)
        pairs=[];closest=None
        for a,b in combinations(frames,2):
            df=b["load_N"]-a["load_N"]
            if abs(df)<10.:
                continue
            d=abs(a["mirror_angles_deg"][:2]-b["mirror_angles_deg"][:2])
            delta=b["torque_Nm"]-a["torque_Nm"]
            g=dict(A=a,B=b,angle_abs_gap_deg=d,load_gap_N=df,signed_resultant_moment_gap_Nm=delta,
                   both_near=bool(np.all(d<=thr)),both_equal_numeric=bool(np.all(d<=1.e-6)))
            if closest is None or d.max()<max(closest["angle_abs_gap_deg"]):
                closest=g
            if np.any(d<=thr):
                pairs.append(g)
        out[key]=dict(eligible_ankles=len(frames),matched_pairs=len([p for p in pairs if p["both_near"]]),
                      closest=closest,pairs=pairs,
                      interpretation="signed comparison at available mechanically verified frames; no extrapolation off tested path")
    dump("同角不同载荷镜像近邻及轴残差.json",out)


if __name__=="__main__":
    with n.free_roll_model():
        path_prefix()
        pair_examples()

