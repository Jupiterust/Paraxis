"""Preserve 17 anchors, independently audit intermediate points and raise the free sole."""
from aa2_unload import *


def sample_dense(cfg,bd,wt,plan,b,log):
    start=b["knots"][0]
    trace=[]
    for j in range(33):
        f=fframe(plan["side"],pose_at(plan,j/32.),"C33",j,zero=j==32,sample=j/32.,path=plan["id"])
        if j%2==0:
            old=b["knots"][j//2]
            q=check(log,cfg,bd,wt,f,f"{plan['id']}/33/{j}/original knot",values=old["ground_grid_N"])
            q["prior_main_node"]=j//2
            assert q["accepted"] and max(abs(np.asarray(q["pose"])-old["pose"]))<1.e-10
            assert q["ground_grid_N"].tolist()==old["ground_grid_N"]
        else:
            lo,hi=b["knots"][j//2:j//2+2]
            q=segment(log,cfg,bd,wt,f,lo,hi,start,f"{plan['id']}/C33/{j}")
            old=b["midpoints"][j//2]
            q["prior_main_node"]=None
            if q["accepted"]:
                q["B_to_C_rebuild_force_diff_N"]=abs(np.asarray(q["ground_grid_N"])-old["ground_grid_N"]).max()
                q["B_to_C_rebuild_torque_diff_Nm"]=abs(np.asarray(q["net_legs_Nm"])-old["net_legs_Nm"]).max()
        trace.append(q)
        if not q["accepted"]:
            break
    return trace


def extras(cfg,bd,wt,trace,plan,log):
    out=[]
    for j in range(len(trace)-1):
        lo,hi=trace[j:j+2]
        if not hi["accepted"]:
            break
        t=(lo["s"]+hi["s"])*.5
        f=fframe(plan["side"],pose_at(plan,t),"C65mid",2*j+1,sample=t,path=plan["id"])
        q=segment(log,cfg,bd,wt,f,lo,hi,trace[0],f"{plan['id']}/C65/{j}")
        out.append(q)
        if not q["accepted"]:
            break
    return out


def lift_attempt(cfg,bd,wt,path,home,goal,log,style):
    side=path["side"]
    code=path["id"]+"_lift_"+style
    p0=np.asarray(home["pose"])
    p1=np.asarray(goal["pose"])
    initial=dict(home,path_id=code,stage="lift",node=0,s=0.)
    chain=[initial]
    for i,t in enumerate(np.linspace(0,1,9)[1:],1):
        a=chain[-1]
        height=t*.005
        linear=(1.-t)*p0+t*p1
        if style=="raised_interior":
            beta=16.*(t*(1.-t))**2
            linear=linear+np.array([-.0015,0.,0.,.002,0.,0.])*beta
        f=fframe(side,linear,"lift",i,height,True,t,code)
        q=solve_reference(log,cfg,bd,wt,f,np.asarray(a["ground_grid_N"]),f"{code}/{i}",cap_reserve=False)
        if not q["accepted"] and style!="linear":
            fit=guard.guarded(log,cfg,bd,side,height,wt,linear)
            f["pose"]=fit["pose"]
            q=solve_reference(log,cfg,bd,wt,f,np.asarray(a["ground_grid_N"]),f"{code}/{i}/guarded pose",cap_reserve=False)
            q["local_guard"]=fit
        if q["accepted"]:
            v=mount_check(initial,a,q)
            q["from_previous"]=v
            if not v["accepted"]:
                q.update(accepted=False,issue="anchor_or_branch_jump")
        chain.append(q)
        if not q["accepted"]:
            break
    # Every 1.25 mm interval already contains its requested .625 mm midpoint.
    # Add .3125 mm between those nodes to check actual pose/load interpolation.
    edges=[]
    for i,(a,b) in enumerate(zip(chain,chain[1:])):
        if not b["accepted"]:
            break
        f=fframe(side,(np.asarray(a["pose"])+b["pose"])*.5,"lift_extra",2*i+1,
                 (a["lift_m"]+b["lift_m"])*.5,True,(a["s"]+b["s"])*.5,code)
        q=segment(log,cfg,bd,wt,f,a,b,initial,f"{code}/short interval/{i}")
        edges.append(q)
        if not q["accepted"]:
            break
    through=0
    for i,(lo,hi) in enumerate(zip(chain,chain[1:])):
        if not hi["accepted"] or i>=len(edges) or not edges[i]["accepted"]:
            break
        through=i+1
    fail=None
    if through+1<len(chain) and not chain[through+1]["accepted"]:
        fail=chain[through+1]
    elif through<len(edges) and not edges[through]["accepted"]:
        fail=edges[through]
    return dict(id=code,style=style,chain=chain,additional_midpoints=edges,passed=through==8,
                last_continuous_node=through,last_continuous_mm=chain[through]["lift_m"]*1000.,
                issue=None if fail is None else fail["issue"],
                pose_rule="piecewise-linear continuous body Euler chart; unloaded flat sole rises strictly along world +Z",
                pressure_rule="persistent anchored support cells, same-force interpolation plus vertical zero-sum moment correction")


def main():
    B=read("B_双侧选定路径及17点验收.json")
    A=read("A_唯一E0及双侧端点复现.json")
    cfg,bd=u.setup();wt=e.spec()
    log=Budget("C","33点与离地短段")
    rows0={}
    for side,q in B.items():
        r=dict(side=side,pass33=False,extra_pass=False,last_verified_lift_mm=0.,lift_pass=False)
        if not q["status"]["pass17"]:
            r["first_failure"]="B17"
            rows0[side]=r
            continue
        st=log.count
        p=q["plan"]
        b=read(p["id"]+"_17节点与区间.json")
        dense=sample_dense(cfg,bd,wt,p,b,log)
        ok=bool(len(dense)==33 and dense[-1]["accepted"])
        extra=extras(cfg,bd,wt,dense,p,log) if ok else []
        full=ok and len(extra)==32 and extra[-1]["accepted"]
        write(p["id"]+"_33及65点独立重建.json",dict(plan=p,knots=dense,additional_midpoints=extra))
        r.update(pass33=ok,extra_pass=full,n33=len(dense),n65_extra=len(extra),path=p["id"],
                 dense_first_failure=None if ok else dense[-1]["issue"],
                 extra_first_failure=None if full or not extra else extra[-1]["issue"])
        if full:
            goal=A["endpoints"][side+"/air"]["interior"]["original"]
            lift=[]
            for mode in LIFT_STYLES:
                sol=lift_attempt(cfg,bd,wt,p,dense[-1],goal,log,mode)
                lift.append(sol)
                print("lift",side,mode,sol["last_continuous_mm"],sol["issue"],flush=True)
                if sol["passed"]:
                    break
            chosen=max(lift,key=lambda x:x["last_continuous_node"])
            write(p["id"]+"_离地短段逐案.json",dict(chosen=chosen["id"],paths=lift))
            r.update(lift_pass=chosen["passed"],lift_id=chosen["id"],last_verified_lift_mm=chosen["last_continuous_mm"],
                lift_issue=chosen["issue"],lift_sampled=len(chosen["chain"]),extra_lift_sampled=len(chosen["additional_midpoints"]))
        assert log.count-st<150
        rows0[side]=r
        print("C",r,flush=True)
    write("C_双侧加密与短段验收.json",rows0)


if __name__=="__main__":
    with n.free_roll_model():
        main()

