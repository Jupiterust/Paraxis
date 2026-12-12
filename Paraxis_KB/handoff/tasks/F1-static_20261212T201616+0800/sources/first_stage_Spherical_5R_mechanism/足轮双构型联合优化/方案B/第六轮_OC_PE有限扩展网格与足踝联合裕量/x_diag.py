"""Coupled finite pressure and true-ankle margins; enforce 16→12→8 by event."""
from functools import lru_cache
from scipy.optimize import minimize
from x_core import *


def modes():
    for q in LEVEL_CAPS:
        gd.MODES[f"coupled{q}"]=(80.,49.,float(q))
        gd.MODES[f"opt{q}"]=(80.,48.99999,float(q)-.00001)


def point_event(id,event,side,stage,pitch,pose,fit,history=None,source=None):
    return dict(id=id,event=event,side=side,stage=stage,pitch_cap_Nm=pitch,
                pressure_cap_kPa=80.,active_limit_deg=49.,pose=pose,lift_m=lift(event),
                source=source,fit=fit,optimizer=history)


def evaluate(log,cfg,setup,event,side,stage,pitch,pose,history=None,source=None):
    typ=f"coupled{pitch}"
    fit=gd.check(log,f"{cfg['id']}/{event}/{side}/{pitch}/{stage}",setup,cfg,typ,event,side,pose,lift(event))
    q=point_event(cfg["id"],event,side,stage,pitch,pose,fit,history,source)
    emit("联合档位逐姿态证据.jsonl",q)
    return q


def formal(row):
    q=row["fit"]
    return q["accepted"] and q.get("formal_zero_pass",False)


def best(rows):
    return min((q for q in rows if q["fit"]["accepted"]),key=lambda q:peak(q["fit"]),default=None)


def collect_current():
    return lines("联合档位逐姿态证据.jsonl")


def proof_group(rows,id,event,tier):
    return [q for q in rows if q["id"]==id and q["event"]==event and q["pitch_cap_Nm"]==tier]


def confirm(log,cfg,setup,e,tier,sources):
    """Rebuild finite contact rows and verify virtual work for each actual side."""
    id=cfg["id"];ground=[]
    for side,a in sources.items():
        if not a or not formal(a) or log.count>=log.cap:continue
        o=gd.check(log,f"{id}/{tier}/{e}/{side}/cert",setup,cfg,f"coupled{tier}",e,side,a["pose"],lift(e))
        state=c.pose_at(cfg,*setup,a["pose"],side,lift(e))
        mech=c.compare_power(state,o) if o["accepted"] else None
        row=dict(id=id,event=e,side=side,pitch_cap_Nm=tier,stage="independent",pose=a["pose"],lift_m=lift(e),
                 source=a["stage"],fit=o,virtual_work=mech,
                 independent_accept=bool(o.get("formal_zero_pass") and mech and mech["combined_peak_error_Nm"]<1.e-6))
        emit("联合档位独立复核.jsonl",row)
        if row["independent_accept"]:ground.append(row)
    return len(ground)==2


def optimize_partial(log,cfg,setup,side,init,branch="joint16_partial",iterations=42):
    # Vertical-force predictor. Correlated finite-area pressure support on
    # each foot is built from the same 5 mm cells as the independent LP.
    k=0 if side=="R" else 1
    total=147.15
    unit=search.BODY
    nrm=search.dirs
    edges=s.FOOT_LIMITS
    @lru_cache(maxsize=100)
    def state(x):
        return c.pose_at(cfg,*setup,x,side)
    def constraints(x):
        st=state(tuple(x[:6]*unit+s.E0))
        if st is None:return np.full(9+8+16+2*len(nrm)+4,-60.)
        weights=np.array([x[6],1-x[6]]) if k==0 else np.array([1-x[6],x[6]])
        delta=x[7:].reshape(2,2)*.10
        vert=np.c_[np.zeros((2,2)),total*weights]
        xy=np.c_[weights[:,None]*st["stance"][:,:2]+delta,np.zeros(2)]
        moments=np.cross(xy-weights[:,None]*st["E"],[0.,0.,total])
        _,gravity,foot,*_=s.load_setup(st)
        torque,*_=s.map_components(st,vert,moments,gravity,foot)
        geom=s.geometry_values(st);geom[3]-=(1.+.00001)/3.
        fromE=st["E"][:,None,:]-st["base"]
        mP=moments[:,None,:]+np.cross(fromE,vert[:,None,:])
        g=n.gravity_axis(st,.18)
        pitch=-g[:,1]-np.einsum("ij,ij->i",st["axes"][:,1],mP[:,1])
        p80=.8
        h=np.concatenate([p80*j.p.support_value(total*w/p80)-total*nrm@q for w,q in zip(weights,delta)])
        return np.r_[geom,(delta-weights[:,None]*edges[0]).ravel()/.02,
                (weights[:,None]*edges[1]-delta).ravel()/.02,
                (CAP-torque.ravel())/2.,(CAP+torque.ravel())/2.,h/3.,
                (15.99999-pitch)/3.,(15.99999+pitch)/3.]
    def eq(x):
        st=state(tuple(x[:6]*unit+s.E0))
        if st is None:return np.full(2,40.)
        w=np.array([x[6],1-x[6]]) if k==0 else np.array([1-x[6],x[6]])
        cop=w@st["stance"][:,:2]+x[7:].reshape(2,2).sum(axis=0)*.10
        return (cop-st["st"]["cg"][:2])/.10
    w=np.array([.10,.90]) if k==0 else np.array([.90,.10])
    x0=np.r_[(np.asarray(init)-s.E0)/unit,.10,(w[:,None]*[-.105,.0]).ravel()/.10]
    bounds=np.vstack(((s.BOUNDS-s.E0[:,None])/unit[:,None],[0.,1.],np.tile([-1.5,1.5],(4,1))))
    res=log.run("SLSQP_coupled_partial",f"{cfg['id']}/{side}/{branch}",minimize,lambda x:x[6],x0,
         method="SLSQP",bounds=bounds,constraints=({"type":"ineq","fun":constraints},{"type":"eq","fun":eq}),
         options={"maxiter":iterations,"ftol":1e-9,"eps":1e-8})
    return res.x[:6]*unit+s.E0,dict(status=res.status,iterations=res.nit,maxiter=iterations,
                  predicted_N=res.x[6]*total,min_test=float(constraints(res.x).min()),message=res.message,
                  maximum_eq=float(abs(eq(res.x)).max()))


def reselect(log,cfg,setup,event,tier,side,pose,label):
    if log.count+2>log.cap:return None
    x,h=gd.optimize_endpoint(log,f"{cfg['id']}/{event}/{side}/{tier}/optim_{label}",setup,cfg,
                                  f"opt{tier}",side,pose,lift(event),calls_max=42)
    return evaluate(log,cfg,setup,event,side,"reselect_"+label,tier,x,h,source=pose)


def evidence(rows,id,event,tier):
    q=proof_group(rows,id,event,tier)
    return {side:best(r for r in q if r["side"]==side) for side in SIDES}


def compute():
    modes()
    log=Ledger("diag","联合16及逐级门槛")
    ver=Ledger("verify","联合档位左右反作用")
    reg=read("执行登记与输入指纹.json")
    grid=read("九点正式独立验收.json")["points"]
    cs0=configs()
    eligible=[(id,e) for id in cs0 for e in EV if grid[id][e]["formal_both"]]
    dump("联合主诊断筛选登记.json",dict(eligible=eligible,baseline_limit=16,finite_initial_order=[
         "previous formally matched","same-posture current 21","joint21 prior O4P4",
         "lower-pitch previous C021 reference"],extensions="12 only after both 16; 8 only after both 12",
         refine_limit=42,full_side_outer_limit=210))
    passes=[]
    with n.free_roll_model():
        # First give every formally qualified point the same fixed 16 and
        # paired 21 opportunity before any numerical reselect.
        for id,e in eligible:
            cfg=cs0[id];setup=c.case_setup(cfg)
            with log.at(id):
                for side in SIDES:
                    q=grid[id][e]["proof_"+side]
                    evaluate(log,cfg,setup,e,side,"fixed_formal",16,q["pose"])
                    evaluate(log,cfg,setup,e,side,"fixed_formal",21,q["pose"])
        for id,e in eligible:
            cfg=cs0[id];setup=c.case_setup(cfg)
            with log.at(id),ver.at(id):
                for side in SIDES:
                    if log.count<log.cap:
                        evaluate(log,cfg,setup,e,side,"adapted_archive",21,flip(reg["joint21_seeds"][e],side))
                result=evidence(collect_current(),id,e,16)
                for side in SIDES:
                    existing=result[side]
                    if existing and formal(existing):continue
                    init=flip(reg["joint21_seeds"][e],side)
                    first=reselect(log,cfg,setup,e,16,side,init,"joint21_seed")
                    if first is None or not formal(first):
                        init=flip(reg["joint16_alternate_seed"][e],side)
                        reselect(log,cfg,setup,e,16,side,init,"low_pitch_seed")
                sources=evidence(collect_current(),id,e,16)
                # If the optimizer reached a better opposite side, verify
                # the reflection through a new pressure matrix on this side.
                refined=[q for q in sources.values() if q and formal(q)]
                if refined:
                    top=min(refined,key=lambda r:peak(r["fit"]))
                    mate=opposite(top["side"])
                    if log.count<log.cap and (sources[mate] is None or
                       peak(top["fit"])<peak(sources[mate]["fit"])-1.e-7):
                        evaluate(log,cfg,setup,e,mate,"mirror_seed_fresh_pressure",16,flip(top["pose"],"L"))
                sources=evidence(collect_current(),id,e,16)
                if all(v and formal(v) for v in sources.values()):
                    passed=confirm(ver,cfg,setup,e,16,sources)
                    if passed:passes.append((id,e,16))
                print(id,e,"joint16",[(k,peak(v["fit"]) if v else None) for k,v in sources.items()],flush=True)

        # Fill compact 21 reference if adaptation lands slightly outside a
        # pressure/angle boundary and same-pose proof is missing.
        for id,e in eligible:
            cfg=cs0[id];setup=c.case_setup(cfg)
            with log.at(id):
                b=evidence(collect_current(),id,e,21)
                x=evidence(collect_current(),id,e,16)
                for side in SIDES:
                    if x[side] and x[side]["fit"]["accepted"] and log.count<log.cap:
                        evaluate(log,cfg,setup,e,side,"same_as_16_witness",21,x[side]["pose"])
                    elif (b[side] is None or not formal(b[side])) and log.count+2<=log.cap:
                        reselect(log,cfg,setup,e,21,side,flip(reg["joint21_seeds"][e],side),"archive")

        # A strict-load endpoint with peak above 11.16 quantifies force
        # failure. Test exact residual loading where needed on the ground.
        for id,e in eligible:
            if e!="ground" or (id,e,16) in passes:continue
            cfg=cs0[id];setup=c.case_setup(cfg)
            with log.at(id):
                b=evidence(collect_current(),id,e,16)
                for side in SIDES:
                    init=b[side]["pose"] if b[side] else flip(reg["joint16_alternate_seed"][e],side)
                    if log.count>=log.cap:break
                    q=evaluate(log,cfg,setup,"remaining",side,"at_single_support_candidate",16,init)
                    if not q["fit"]["accepted"] and log.count+2<=log.cap:
                        x,h=optimize_partial(log,cfg,setup,side,init)
                        evaluate(log,cfg,setup,"remaining",side,"reselect_partial",16,x,h,source=init)

        for tier,parent in ((12,16),(8,12)):
            queue=[(id,e) for id,e,q in passes if q==parent]
            queue.sort(key=lambda z:max(peak(v["fit"]) for v in evidence(collect_current(),*z,parent).values() if v))
            for id,e in queue:
                cfg=cs0[id];setup=c.case_setup(cfg);prev=evidence(collect_current(),id,e,parent)
                with log.at(id),ver.at(id):
                    for side in SIDES:
                        if log.count>=log.cap:break
                        source=prev[side]["pose"]
                        f=evaluate(log,cfg,setup,e,side,"fixed_paired_parent",tier,source)
                        if not formal(f):
                            reselect(log,cfg,setup,e,tier,side,source,"parent_pose")
                    eligible_tier=evidence(collect_current(),id,e,tier)
                    if all(v and formal(v) for v in eligible_tier.values()) and confirm(ver,cfg,setup,e,tier,eligible_tier):
                        passes.append((id,e,tier))
        dump("联合门槛通过及调用停点.json",dict(eligible=eligible,passing=passes,
             actual_diag=log.count,actual_verify=ver.count,diagnostic_ceiling=log.cap))
    print("joint",log.count,"independent",ver.count,"passes",passes,flush=True)


if __name__=="__main__":compute()

