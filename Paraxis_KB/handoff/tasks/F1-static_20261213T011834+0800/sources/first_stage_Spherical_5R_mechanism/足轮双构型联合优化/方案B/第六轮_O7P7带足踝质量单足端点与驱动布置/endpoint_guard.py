"""Independent inward-boundary and ideal-layer checks; no new layout."""
from endpoint_audit import *


def guarded(log,cfg,bundle,side,lift,hardware,body):
    goal=(np.asarray(body)-ORIGIN)/Scale
    @lru_cache(maxsize=70)
    def row(v):
        a=prepare(cfg,bundle,side,np.asarray(v)*Scale+ORIGIN,lift,hardware)
        if a is None:
            return None
        st,hw,d=a
        q=d["margins_scaled"].copy()
        q[3]-=.002/3.
        start=9+4+len(HULL)
        q[start:start+2]-=.005/4.
        q[start+2:start+66]-=.0002
        return np.r_[q,(11.16-abs(d["tau"]))/3.]
    m=9+4+len(HULL)+2+64+4+8
    def cons(v):
        a=row(tuple(v))
        return np.full(m,-10.) if a is None else a
    b=((s.BOUNDS-ORIGIN[:,None])/Scale[:,None])
    eps=np.array([.008,.008,.02,.02,.012,.010])/Scale
    bounds=np.c_[np.maximum(b[:,0],goal-eps),np.minimum(b[:,1],goal+eps)]
    p=log.run("SLSQP_guarded_independent_boundary",f"{side}/{lift:.3f}/guards",minimize,
        lambda v:float((v-goal)@(v-goal)),np.clip(goal,*bounds.T),method="SLSQP",bounds=bounds,
        constraints={"type":"ineq","fun":cons},options=dict(maxiter=32,ftol=1.e-11,eps=1.e-8))
    return dict(status=p.status,minimum=float(min(cons(p.x))),iterations=p.nit,message=p.message,pose=p.x*Scale+ORIGIN)


def run():
    cfg,bundle=u.setup(); wt=spec(); routes=source()
    a=read("独立验收与三层复算.json")["rows"]
    # One matched, local attempt per event. The published lowest-peak
    # stations remain in the previous table and keep their own raw margin.
    dump("临界独立复核登记.json",dict(events=4,matched_per_event_calls=3,local_iters=32,
        guards=dict(active_deg=.002,pitch_Nm=.005,capacity_facet=.0002),
        unchanged_hardware="AA2",position_trust_m=[.008,.008,.010],rotation_trust_rad=[.02,.02,.012],
        aim="avoid reliance on round-off at angle and torque bounds; distinct from lowest-known peaks"))
    log=Ledger("I","临界内缩及必要扳手")
    result=[]
    for x in a:
        if x["event"]=="E0":
            continue
        side,e=x["side"],x["event"]
        f=event_frame(routes,side,e)
        bare=prepare(cfg,bundle,side,x["pose"],f["lift_m"],dict(wt,parts=[]))[2]
        opt=guarded(log,cfg,bundle,side,f["lift_m"],wt,x["pose"])
        q=evaluate_proof(log,cfg,bundle,side,e,wt,f,opt)
        print("guard",side,e,opt["status"],q["passed"],q["p"]["peak_Nm"] if q["passed"] else opt["minimum"],flush=True)
        result.append(dict(side=side,event=e,original_pose=x["pose"],standalone_ideal_necessary=bare,
             bare_model_diagnostics=dict(required_pitch_Nm=max(abs(bare["ankle"][:,1])),
                   pitch_excess_Nm=max(abs(bare["ankle"][:,1]))-16.,leg_peak_Nm=bare["max_torque"],
                   reason="unique resultant wrench at same world pose; true foot mass retained. AA2 removed"),
             supplemental_pose=q,outer=opt))
    dump("临界内缩复配及理想层必要扳手.json",result)


def evaluate_proof(log,cfg,bundle,side,event,wt,f,opt):
    p=rc.evaluate(log,cfg,bundle,f,wt,"actual",label=f"{side}/{event}/inward IPM",original_pose=opt["pose"])
    i=rc.evaluate(log,cfg,bundle,f,wt,"actual",label=f"{side}/{event}/inward DS",original_pose=opt["pose"],method="highs-ds") if p["accepted"] else None
    a=prepare(cfg,bundle,side,opt["pose"],f["lift_m"],wt)[2] if p["accepted"] else None
    g=(i is not None and i["accepted"] and i["margins"]["active49_deg"]>=.002-1.e-7
       and i["margins"]["foot_Pitch_Nm"]>=.005-1.e-7 and max(a["roll_pitch_combo_polygon_fraction"])<=1.-.0002+1.e-7)
    if g:
        check_law(i,side,event,f,a)
    return dict(passed=bool(g),p=p,fresh=i)


if __name__=="__main__":
    with n.free_roll_model():
        run()

