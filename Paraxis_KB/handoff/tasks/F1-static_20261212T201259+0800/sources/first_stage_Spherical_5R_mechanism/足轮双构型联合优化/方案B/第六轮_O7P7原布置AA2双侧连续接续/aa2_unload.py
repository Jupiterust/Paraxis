"""Matched 17-node unloading continuation and explicit contact intervals."""
from aa2_model import *
from functools import lru_cache


def body_plan(side,kind,start,end,base):
    p=np.asarray([q["pose"] for q in base])
    tau=np.linspace(0.,1.,17)
    target=end-p[-1]
    if kind=="archive_warp":
        nodes=p+tau[:,None]**2*target
    elif kind=="late_retarget":
        nodes=p+tau[:,None]**3*target
    elif kind=="mid_retarget":
        nodes=p+(tau**.65)[:,None]*target
    else:
        z=tau if kind=="linear" else tau*tau*(3.-2.*tau)
        nodes=start+z[:,None]*(end-start)
    nodes=np.clip(nodes,*s.BOUNDS.T)
    nodes[0]=start
    nodes[-1]=end
    return dict(id=side+"_"+kind,side=side,kind=kind,knots=nodes,progress=tau,
                rule="straight segment interpolation in continuous stored angular chart" if kind=="linear" else
                "PCHIP through 17 pose knots in the same continuous angular chart")


def pose_at(plan,t):
    nodes=np.asarray(plan["knots"])
    if plan["kind"]=="linear":
        return (1.-t)*nodes[0]+t*nodes[-1]
    return PchipInterpolator(plan["progress"],nodes,axis=0)(t)


def centered(cfg,bundle,wt,f):
    v=u.state(cfg,bundle,f["side"],f["pose"],f["lift_m"])
    return None if v is None else rm.local_state(v,wt)[0]


def contact_guess(cfg,bundle,wt,f,a,b,weight):
    st=centered(cfg,bundle,wt,f)
    ta=np.asarray(a["ground_grid_N"]);tb=np.asarray(b["ground_grid_N"])
    val=(1.-weight)*ta+weight*tb
    if st is None:
        return val,None
    return rm.exact_interpolation(st,ta,tb,weight)


def mount_check(first,a,b):
    if not b["accepted"]:
        return None
    ga,gb=a["state"],b["state"]
    p=np.asarray(gb["centers_C_D_P_E_W_A_m"])-ga["centers_C_D_P_E_W_A_m"]
    d=rc.comparator(a,b)
    g0=np.asarray(first["state"]["stance_reference_m"]).copy()
    g0[1-u.support(b["side"]),2]+=b["lift_m"]
    plate=np.asarray(b["sole_orientation_world"])-first["sole_orientation_world"]
    yaw=np.asarray(gb["ankle_intrinsic_deg"])[:,2]
    d.update(sole_anchor_error_mm=1000*abs(g0-gb["stance_reference_m"]).max(),
        sole_orientation_error=abs(plate).max(),joint_center_step_mm=1000*abs(p).max(),
        lower_branch_sine=float(min(b["transmission_sine"])),theta_phi_delta_deg=(
            np.asarray(gb["theta_phi_deg"])-ga["theta_phi_deg"]+180.)%360.-180.,
        installed_yaw_rad=np.deg2rad(yaw),
        local_unload_force_increase_N=d["world_forces_delta_N"][1-u.support(b["side"]),2])
    valid=(d["sole_anchor_error_mm"]<1.e-6 and d["sole_orientation_error"]<1.e-9 and
        abs(d["motor_angle_delta_deg"]).max()<15. and d["joint_center_step_mm"]<85. and
        d["lower_branch_sine"]>=s.TRANSMISSION_SINE-1.e-7)
    return dict(accepted=bool(valid),**d)


def solve_reference(log,cfg,bd,wt,f,ref,tag,cap_reserve=True):
    z=check(log,cfg,bd,wt,f,tag+"/algebraic",values=ref)
    previous=[z["issue"]]
    if z["accepted"]:
        return dict(z,allocation="exact equilibrium correction of same-grid interpolation",
                    allocation_change_peak_N=0.,prior_fit_issues=previous)
    for pad,method in ((52.,"highs-ipm"),(78.,"highs-ipm"),(None,"highs-ipm"),(None,"highs-ds")):
        if pad is not None and not cap_reserve:
            continue
        zz=check(log,cfg,bd,wt,f,tag+f"/{pad}/{method}",ref=ref if method=="highs-ipm" else None,
                 method=method,pressure_cap=pad)
        previous.append(zz["issue"])
        if zz["accepted"]:
            return dict(zz,allocation=f"finite-grid reallocation {method} ({pad or 80:g} kPa cap)",
                        prior_fit_issues=previous,allocation_change_peak_N=abs(np.asarray(zz["ground_grid_N"])-ref).max())
        z=zz
        issue=z["issue"] or ""
        if issue in ("closure","active_deg","active49","theta_deg","joint_time_range","sole_contact_gap","roll_deg","yaw_deg","ankle_closure_mm"):
            break
    return dict(z,prior_fit_issues=previous)


def terminal_pressure(log,cfg,bd,wt,pose,side,archived):
    f=fframe(side,pose,"B17",16,zero=True,sample=1.)
    i=u.support(side)
    r=np.zeros((NGRID,3))
    r[i*CELLS:(i+1)*CELLS,2]=TOTAL/CELLS
    q=solve_reference(log,cfg,bd,wt,f,r,f"{side}/terminal balanced packing")
    if not q["accepted"]:
        q=check(log,cfg,bd,wt,f,f"{side}/terminal archived",values=archived["ground_grid_N"])
    assert q["accepted"]
    return q


def segment(log,cfg,bd,wt,f,lo,hi,first,tag,*,strict_grid=False):
    ref,correction=contact_guess(cfg,bd,wt,f,lo,hi,.5)
    if strict_grid:
        res=check(log,cfg,bd,wt,f,tag+"/explicit interpolation",values=ref)
        res["allocation"]="analytic pressure and traction continuation"
    else:
        res=solve_reference(log,cfg,bd,wt,f,ref,tag,cap_reserve=False)
    if res["accepted"]:
        a=mount_check(first,lo,res)
        b=mount_check(first,res,hi)
        res["connections"]=dict(from_previous=a,to_next=b)
        if not a["accepted"] or not b["accepted"]:
            res.update(accepted=False,issue="anchor_or_branch_jump")
    res["algebraic_correction_peak_N"]=correction
    res["links"]=dict(from_node=lo["node"],to_node=hi["node"],
                       s0=lo["s"],s1=hi["s"])
    return res


def continuous_trial(cfg,bd,wt,side,plan,first,finish,log):
    u0=dict(first,side=side,path_id=plan["id"],stage="B17",s=0.,node=0)
    accepted=[u0]
    middle=[]
    shots=[]
    for i,t in enumerate(plan["progress"][1:],1):
        f=fframe(side,pose_at(plan,t),"B17",i,zero=i==16,sample=t,path=plan["id"])
        prev=accepted[-1]
        if i==16:
            p=check(log,cfg,bd,wt,f,plan["id"]+"/terminal freeze",values=finish["ground_grid_N"])
        else:
            r,delta=contact_guess(cfg,bd,wt,f,prev,finish,1./(17.-i))
            p=solve_reference(log,cfg,bd,wt,f,r,f"{plan['id']}/17/{i}")
            p["algebraic_correction_peak_N"]=delta
        shots.append(p)
        if not p["accepted"]:
            break
        d=mount_check(u0,prev,p)
        p["from_previous"]=d
        if not d["accepted"]:
            p.update(accepted=False,issue="anchor_or_branch_jump")
            break
        xrt=fframe(side,pose_at(plan,(prev["s"]+t)*.5),"Bmid",2*i-1,sample=(prev["s"]+t)*.5,path=plan["id"])
        mid=segment(log,cfg,bd,wt,xrt,prev,p,u0,f"{plan['id']}/B interval {i-1}-{i}")
        middle.append(mid)
        if not mid["accepted"]:
            break
        accepted.append(p)
    last=accepted[-1]
    bad=(middle[-1] if middle and not middle[-1]["accepted"] else shots[-1] if shots and not shots[-1]["accepted"] else None)
    issue=None if bad is None else {k:bad.get(k) for k in ("stage","node","s","pose","issue","state","margins",
                                                          "geometry_margins","links","prior_fit_issues","analytic_single_support","errors")}
    return dict(plan=plan,knots=accepted,midpoints=middle,all_node_shots=shots,
         status=dict(last_node=last["node"],pass17=bool(last["node"]==16 and last["zero"]),
             remaining_unload_N=last["foot_load_N"][1-u.support(side)][2],
             attempted_nodes=len(shots),failed=issue,midpoint_count=len(middle)))


def cap_only_probe(ledger,cfg,bd,wt,f):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    if st is None:
        return None
    poly,ids,hw,_,st1=rc.build(st,bd,f["side"],f["zero"],f["lift_m"],wt,"mass")
    if poly is None:
        return None
    z=ledger.lp(f["path_id"]+"/diagnose mass only",poly)
    if not z.success:
        return dict(status=z.status,message=z.message)
    m=rc.metrics(st1,poly,ids,z.x,hw,None,wt,f["side"],f["zero"])
    return dict(status=z.status,leg_peak_Nm=m["peak_Nm"],ankle_Nm=m["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])


def main():
    assert read("A_唯一E0及双侧端点复现.json")["passed"]
    A=read("A_唯一E0及双侧端点复现.json")
    wt=e.spec(); cfg,bd=u.setup(); routes=e.source()
    lp=Budget("B","原布置双侧连续17节点")
    selected={}
    for side in SIDES:
        p0=np.asarray(A["E0"]["pose"])
        end=A["endpoints"][side+"/ground"]["interior"]["original"]
        p1=np.asarray(end["pose"])
        target=terminal_pressure(lp,cfg,bd,wt,p1,side,end)
        start=lp.count
        best=None
        for opt in PLANS:
            plan=body_plan(side,opt,p0,p1,routes[side]["B"])
            g=continuous_trial(cfg,bd,wt,side,plan,A["E0"],target,lp)
            write(plan["id"]+"_17节点与区间.json",g)
            st=g["status"]
            stream("B_逐案停点.jsonl",dict(side=side,plan=plan,status=st))
            d=st["failed"]
            print("B",side,opt,st["last_node"],st["remaining_unload_N"],None if d is None else
                  (d["stage"],d["node"],d["issue"]),flush=True)
            if best is None or st["last_node"]>best["status"]["last_node"]:
                best=g
            if st["pass17"] or lp.count-start>=87:
                break
        selected[side]=dict(plan=best["plan"],status=best["status"])
        assert lp.count-start<240
    write("B_双侧选定路径及17点验收.json",selected)


if __name__=="__main__":
    with n.free_roll_model():
        main()

