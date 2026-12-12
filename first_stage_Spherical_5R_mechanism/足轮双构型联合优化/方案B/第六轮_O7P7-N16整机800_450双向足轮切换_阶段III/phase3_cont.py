"""Correct the wheel tested_deg=null interpretation and check affected fragments."""
from phase3_check import *

def finish(ctx):
    d=j(OUT/"D_两向补充证据.json")
    tr=make_track(ctx)
    t0=tr["end"]
    initial=controls(ctx,t0,True);initial["s"]=0.
    st0,v0,issue=flat_four(ctx,tr,0.)
    assert issue is None,(issue,v0["issues"])
    assert maxabs(st0["stance"]-t0["stance"])<1e-9 and maxabs(st0["motor_deg"]-t0["motor_deg"])<1e-9
    assert maxabs(st0["pressure_lowest_m"]-t0["pressure_lowest_m"])<1e-9
    ref=[(t0,initial)]
    new=[]
    for entry in d["reverse_wheel_prefix"]:
        s=entry["s"]
        st,geom,err=flat_four(ctx,tr,s)
        rec=dict(s=s,route="C1",geom=geom,issue=err)
        if err is None:
            rr=stat(ctx,st,geom,"C","load",f"C1_{s:.7f}_平面滚动静力")
            rec["static"]={k:v for k,v in rr.items() if k!="witness"}
            if rr["passed"]:ref.append((st,geom))
        new.append(rec)
    d["reverse_wheel_prefix"]=new
    d["reverse_last_conditional_S"]=ref[-1][1]["s"]
    d["rolling"]=[]
    phase={w:0. for w in RNAMES}
    for a,b in zip(ref,ref[1:]):
        for r in arc_check(ctx,a,b):
            phase[r["wheel"]]+=r["delta_theta_rad"]
            r["phase_from_450_rad"]=phase[r["wheel"]]
            d["rolling"].append(r)
    if len(ref)>1:
        st,geom=ref[-1]
        again=stat(ctx,st,geom,"D","reverse","D_C1四轮局部滚动末节点",method="highs-ds")
        d["independent_last_wheel_snapshot"]={k:v for k,v in again.items() if k!="witness"}
    for alt in d["secondary_minimal_contact"]:
        if alt["route"]!="C2" or "candidate" not in alt:continue
        z=alt["candidate"]
        st=read_pose(z,ctx)
        ans=stat(ctx,st,z,"C","load","C2_0.125_双足同时触地_孤立静力")
        alt["static_isolated"]={k:v for k,v in ans.items() if k!="witness"}
        if ans["passed"]:
            w=ans["witness"]
            alt["two_feet_isolated_normal_N"]=w["metrics"]["force_world_by_contact_role"][:,0,2]
    d["archive_fix"]="原始端点 grade=0 且 tested_deg=null；用 None 重建而非将踝 Pitch 置零。早先无求解档位诊断留存。"
    save("D_两向补充证据.json",d)
    print("corrected C1",[(r["s"],r["issue"],r.get("static",{}).get("passed")) for r in new],flush=True)
    print("C2",[(r["s"],r.get("static_isolated",{}).get("passed")) for r in d["secondary_minimal_contact"] if r["route"]=="C2"],flush=True)

if __name__=="__main__":
    finish(context())
