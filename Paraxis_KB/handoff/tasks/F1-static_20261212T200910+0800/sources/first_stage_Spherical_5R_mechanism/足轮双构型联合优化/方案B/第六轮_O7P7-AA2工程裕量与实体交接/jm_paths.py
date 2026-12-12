"""Bounded pose refinements and full-sample reviews for the signed v1.0."""
from jm_core import *
from scipy.interpolate import PchipInterpolator

MODES={"balanced":np.array([1.,1.,1.,1.]),"leg":np.array([.60,1.45,1.45,1.25]),
       "interfaces":np.array([1.40,.70,.70,.70])}
COMMON=(64,66,72,80)
FRAME_NAMES=("ground","air0.625","air2.5","air5")


def point_values(a):
    return np.array([a["max_torque"],abs(a["active"]).max(),abs(a["ankle"][:,1]).max(),
                    max(a["roll_pitch_combo_polygon_fraction"])])


def candidates_at(log,cfg,bd,wt,frame0,seeds,mode):
    side=frame0["side"];h=frame0["lift_m"]
    x0=np.asarray(frame0["pose"])
    radii=np.asarray(POS)
    obounds=s.BOUNDS
    bounds=np.vstack([np.c_[np.maximum(obounds[:,0],x0-radii),np.minimum(obounds[:,1],x0+radii)],[-1.,4.]])
    bounds[:6]=(bounds[:6]-e.ORIGIN[:,None])/e.Scale[:,None]
    W=MODES[mode]
    # Scaled common deficit. All original limits remain hard.
    @lru_cache(maxsize=120)
    def calc(k):
        return e.prepare(cfg,bd,side,np.asarray(k)*e.Scale+e.ORIGIN,h,wt)
    def limits(z):
        p0=calc(tuple(z[:6]))
        if p0 is None:
            return np.full(9+4+len(e.HULL)+2+64+4+8,-25.)
        p0=p0[2]
        a=point_values(p0)
        return np.r_[p0["margins_scaled"],(HARD[:4]-a)/DELTA[:4]-1.e-7,
                     z[-1]*W-(a-TARGET[:4])/DELTA[:4]]
    xz=(x0-e.ORIGIN)/e.Scale
    results=[]
    for seed_name,start in seeds:
        zg=np.clip((np.asarray(start)-e.ORIGIN)/e.Scale,*bounds[:6].T)
        sol=log.run("SLSQP_closed_single_foot_minimax",f"{side}/{tag(frame0)[-1]}/{mode}/{seed_name}",
            minimize,lambda z:float(z[6]+.002*np.sum((z[:6]-xz)**2)),np.r_[zg,3.],
            method="SLSQP",bounds=bounds,constraints={"type":"ineq","fun":limits},
            options=dict(maxiter=MAXITER,ftol=3.e-9,eps=1.e-8))
        a=calc(tuple(sol.x[:6]))
        q=dict(mode=mode,seed=seed_name,tag=tag(frame0),pos=sol.x[:6]*e.Scale+e.ORIGIN,
               optimizer=int(sol.status),calls=sol.nfev,iterations=sol.nit,constraint=float(min(limits(sol.x))),
               epigraph=sol.x[-1],analytic=None if a is None else a[2],
               values=None if a is None else point_values(a[2]),message=sol.message)
        results.append(q);append("C_端点局部搜索原始日志.jsonl",q)
    # Include the frozen endpoint as a feasible fallback.
    b=e.prepare(cfg,bd,side,x0,h,wt)[2]
    results.append(dict(mode=mode,seed="unchanged",tag=tag(frame0),pos=x0,optimizer=None,
                        constraint=b["minimum_other_margin"],analytic=b,values=point_values(b)))
    ranked=sorted([r for r in results if r["analytic"] is not None and
        min(r["analytic"]["margins_scaled"])>=-1.e-7 and max((r["values"]-HARD[:4])/DELTA[:4])<=1.e-7],
        key=lambda r:max((r["values"]-TARGET[:4])/(W*DELTA[:4])))
    for r in ranked:
        f=frame(frame0,r["pos"],f"C-{mode}-{side}")
        pack=actual_press(log,cfg,bd,wt,f,frame0,75.)
        if pack["accepted"]:
            return dict(solution=r,witness=pack)
    raise RuntimeError(f"archived fallback lacked a valid witness for {side}/{h}/{mode}")


def allocate_with_rhs(log,cfg,bd,wt,f,reference,old):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    if st is None:
        return dict(f,accepted=False,issue="closure")
    issue=u.geom(st,f["side"],f["lift_m"])
    if issue:
        return dict(f,accepted=False,issue=issue,geometry_margins=s.geometry_margin(st),
                    active_angles_deg=st["motor_deg"],theta_phi_deg=st["theta_phi"])
    q=actual_press(log,cfg,bd,wt,f,old,75.)
    if q["accepted"] and (q["zero"] or score(q)<=.08):
        return q
    if q["zero"] and not q["accepted"]:
        return q
    # Fixed pose: preserve upper contact equilibrium while first trying all
    # exploration caps. Original hard-system fallbacks retain the exact row.
    # Add the reduced pitch and capacity rows to the existing model using
    # their actual signed external moment map.
    from scipy import sparse
    sy,ids,hw,h,st1=rc.build(st,bd,f["side"],f["zero"],f["lift_m"],wt,"actual")
    x=sy["obj"]
    axes=-sy["qF"]
    gravity=-sy["q"]
    side_axes=[]
    rhs=[]
    for j in (0,1):
        for sg in (1.,-1.):
            side_axes.append(sg*axes[j*3+1]);rhs.append(15.5-sg*gravity[j*3+1])
        k=[j*3,j*3+1]
        side_axes.extend(POLY@axes[k]);rhs.extend(.95*FACET-POLY@gravity[k])
    options=dict(sy,ub=sparse.vstack([sy["ub"],np.asarray(side_axes)],format="csr"),
                 u=np.r_[sy["u"],rhs],bounds=list(sy["bounds"]))
    options["bounds"][-1]=(0.,10.66)
    for k in range(2,len(options["bounds"])-1,3):
        options["bounds"][k]=(0.,min(options["bounds"][k][1],75./40.))
    prior=reference
    if q["accepted"]:
        prior=np.asarray(q["ground_grid_N"])
    P=u.proximity(options,ids,prior)
    res=log.lp(f"{f['path_id']}/{f['stage']}/{f['node']}/goal pressure reflow",P)
    r=None
    if res.success:
        r=dict(f,**rc.metrics(st1,options,ids,res.x[:len(x)],hw,h,wt,f["side"],f["zero"]),
               source="contact reflow with tighter target bounds",pressure_protocol="independent contact LP at five-goal targets")
    if r and r["accepted"]:
        return r
    return dict(q,target_reflow_status=int(res.status),target_reflow_message=str(res.message))


def chart(track,joints,profile,ramp):
    x=np.asarray([v["pose"] for v in track])
    z=np.zeros_like(x)
    shifts=np.asarray(joints)-x[list(COMMON)]
    tau=np.linspace(0.,1.,65)
    z[:65]=tau[:,None]**ramp*shifts[0]
    options=PchipInterpolator([0.,.625,2.5,5.],shifts,axis=0)
    z[65:]=options(np.asarray([v["lift_m"]*1000. for v in track[65:]]))
    body=x+z
    clipped=np.clip(body,*s.BOUNDS.T)
    return dict(profile=profile,ramp=ramp,offset=z,poses=clipped,
                user_chart="archived geometry plus cubic offset by stage, continuity at the exact zero-load seam",
                maximum_offset=abs(clipped-x).max(axis=0))


def validate_track(log,cfg,bd,wt,track,policy,common,indices):
    rows=[]
    failure=None
    for j in indices:
        x=track[j]
        ft=frame(x,policy["poses"][j],policy["id"])
        if j==0:
            row=dict(common,side=x["side"],path_id=policy["id"])
        else:
            prior=np.asarray(rows[-1]["ground_grid_N"])
            row=allocate_with_rhs(log,cfg,bd,wt,ft,prior,x)
            if not row["accepted"]:
                failure=dict(index=j,row=row)
                break
            # The atlas's original angle/closure/root are retained. At the
            # 17/9-node coarse grid, large jumps would force a recheck.
            con=p.mount_check(rows[0],rows[-1],row)
            if not con["accepted"]:
                failure=dict(index=j,row=dict(row,accepted=False,issue="continuation_anchor_or_branch",connection=con))
                break
            row["connection"]=con
        row.update(index=j,source_frame=tag(x),source_metrics=vals(x),values=vals(row))
        rows.append(row)
    return dict(status=failure is None,rows=rows,failure=failure,max_value=np.array([vals(x) for x in rows]).max(axis=0),
                coverage=list(indices),sample_count=len(rows))


def C():
    assert (HERE/"B_双侧配载与五目标.json").is_file()
    cfg,bd=u.setup();wt=e.spec();lp=Budget("C","同侧局部姿态与接续粗查")
    old={side:read(f"B_{side}_全程定姿重配.json") for side in SIDES}
    results={}
    for side in SIDES:
        x=old[side]
        other="L" if side=="R" else "R"
        modes={}
        for mode in MODES:
            chosen=[]
            continuing=None
            for j in COMMON:
                f=x[j]
                mirror=np.asarray(old[other][j]["pose"])*e.MIRROR
                adjacent=np.asarray(x[j-1]["pose"])
                if continuing is not None:
                    preceding=COMMON[len(chosen)-1]
                    adjacent=np.asarray(continuing)+np.asarray(x[j]["pose"])-x[preceding]["pose"]
                v=candidates_at(lp,cfg,bd,wt,f,list(zip(SEEDS,[f["pose"],adjacent,mirror])),mode)
                chosen.append(v)
                continuing=v["witness"]["pose"]
            modes[mode]=chosen
            print("C endpoints",side,mode,[np.round(vals(y["witness"]),6).tolist() for y in chosen],flush=True)
            if all(max(vals(y["witness"])-TARGET)<=1.e-6 for y in chosen):
                break
        plans=[];counter=0
        for mode,anchors in modes.items():
            p0=[a["witness"]["pose"] for a in anchors]
            for ramp in (2.,3.):
                q=chart(x,p0,mode,ramp)
                q["id"]=f"C-{side}-{mode}-{int(ramp)}"
                assert np.max(q["maximum_offset"]-POS)<1.e-8
                r=validate_track(lp,cfg,bd,wt,x,q,x[0],list(range(0,65,4))+list(range(66,81,2)))
                plans.append(dict(policy=q,result=r))
                counter+=1
                print("C route",side,q["id"],r["status"],r["max_value"],
                      None if r["failure"] is None else r["failure"]["index"],flush=True)
                if r["status"]:
                    break
        write(f"C_{side}_各权衡端点与主节点搜索.json",dict(anchors=modes,paths=plans))
        results[side]=dict(profiles=list(modes),tested=counter)
    write("C_双侧有界姿态搜索索引.json",results)


def D():
    old={side:read(f"B_{side}_全程定姿重配.json") for side in SIDES}
    cfg,bd=u.setup();wt=e.spec();lp=Budget("D","双侧65及离地17完整复核")
    out={}
    for side in SIDES:
        start_used=lp.count
        w=read(f"C_{side}_各权衡端点与主节点搜索.json")
        x=old[side]
        good=[]
        backups=[]
        for y in w["paths"]:
            if not y["result"]["status"]:
                backups.append(y)
                continue
            q=y["policy"]
            full=validate_track(lp,cfg,bd,wt,x,q,x[0],range(81))
            write(f"D_{q['id']}_路径与节点.json",dict(policy=q,proof=full))
            scores=full["max_value"]
            result=dict(id=q["id"],accepted=full["status"],worst=scores,meets_explore=scores<=TARGET+1.e-7,
                        file=f"D_{q['id']}_路径与节点.json",maximum_offset=q["maximum_offset"],
                        n=full["sample_count"],first_failure=full["failure"])
            good.append(result)
            print("D",side,q["id"],full["status"],scores,"fail",None if full["failure"] is None else full["failure"]["index"],flush=True)
            if full["status"] and all(result["meets_explore"]):
                break
        fallback=np.array([vals(v) for v in x]).max(axis=0)
        good.append(dict(id=f"Bfixed_{side}",accepted=True,worst=fallback,meets_explore=fallback<=TARGET+1.e-7,
                         file=f"B_{side}_全程定姿重配.json",maximum_offset=np.zeros(6),n=81,first_failure=None))
        passed=[y for y in good if y["accepted"]]
        envelop=[y for y in passed if not any(np.all(a["worst"]<=np.asarray(y["worst"])+1.e-7) and
                       np.any(a["worst"]<np.asarray(y["worst"])-1.e-7) for a in passed)]
        best=min(passed,key=lambda q:max((q["worst"]-TARGET)/DELTA))
        out[side]=dict(chosen=best,cases=good,pareto=[q["id"] for q in envelop],
                       coarse_prefixes_without_full=[dict(id=y["policy"]["id"],n=y["result"]["sample_count"],
                         failure=y["result"]["failure"]) for y in backups])
        assert lp.count-start_used<150
    write("D_双侧最终路径和取舍矩阵.json",out)


if __name__=="__main__":
    import argparse
    q=argparse.ArgumentParser()
    q.add_argument("phase",choices=("C","D"))
    with n.free_roll_model():
        {"C":C,"D":D}[q.parse_args().phase]()

