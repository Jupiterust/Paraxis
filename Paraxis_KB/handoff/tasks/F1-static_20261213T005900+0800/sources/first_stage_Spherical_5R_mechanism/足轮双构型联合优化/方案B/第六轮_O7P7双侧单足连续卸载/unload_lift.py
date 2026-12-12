"""Local, fixed-geometry lift continuation from the verified point."""
from functools import lru_cache
from scipy.optimize import minimize
from unload_model import *
from unload_path import branch_ok, stamp, fixed_anchors
from unload_verify import midpoint_audit

SCALE=s.COORD_SCALE
CENTER=s.E0
PRESSURE_HULL=.8*t.j.p.support_value(TOTAL/.8)/TOTAL
NORMALS=t.search.dirs


def metrics(cfg,bundle,side,pose,rise):
    st=state(cfg,bundle,side,pose,rise)
    if st is None:
        return None
    k=support(side)
    cg,g,foot,*_=s.load_setup(st)
    point=np.r_[cg[:2],0.]
    force=np.zeros((2,3))
    force[k,2]=TOTAL
    motor,*_=s.map_components(st,force,np.cross(point-st["E"],force),g,foot)
    p=n.gravity_axis(st,.18)
    p[k]+=np.einsum("ij,ij->i",st["axes"][k],np.cross(point-st["base"][k],force[k]))
    cop=t.search.coP_fixed(st,k,cg)
    pressure_hull=PRESSURE_HULL-NORMALS@cop
    gm=s.geometry_values(st).copy()
    gm[3]-=1./3.
    return motor.ravel(),-p[:,1],gm,cop,pressure_hull


def detail(a):
    if a is None:
        return dict(closure=False)
    motor,pitch,gm,cop,hull=a
    return dict(closure=True, signed_motor_Nm=motor, signed_pitch_Nm=pitch,geom_scaled=gm,
                min_pressure_hull_mm=1000.*min(hull),cop_m=cop,
                leg_excess_Nm=max(abs(motor))-CAP, pitch_excess_Nm=max(abs(pitch))-PITCH,
                upper_angle_excess_deg=-gm[3]*3.)


def local(log,cfg,bundle,side,anchor,target,rise,tag,*,extra=0.):
    lo,hi=s.BOUNDS.T
    target=np.clip(target,lo,hi)
    x0=np.clip(anchor,lo,hi)
    @lru_cache(maxsize=96)
    def data(x):
        return metrics(cfg,bundle,side,np.asarray(x)*SCALE+CENTER,rise)
    def ine(x):
        a=data(tuple(x))
        if a is None:
            return np.full(9+16+4+4+len(PRESSURE_HULL),-10.)
        tau,p,g,cop,h=a
        # Give numerical LPs a small positive way through the torque/angle
        # boundary, proportional to actual clearance rather than a new limit.
        z=g.copy()
        z[3]-=(1.e-5+extra*.08)/3.
        return np.r_[z,(CAP-1.e-5-extra-tau)/3.,(CAP-1.e-5-extra+tau)/3.,
                     (PITCH-1.e-5-p)/5.,(PITCH-1.e-5+p)/5.,
                     (cop-s.FOOT_LIMITS[0])/.025,(s.FOOT_LIMITS[1]-cop)/.025,
                     (h-1.e-8)/.025]
    bounds=np.c_[(lo-CENTER)/SCALE,(hi-CENTER)/SCALE]
    z1=(target-CENTER)/SCALE
    z0=(x0-CENTER)/SCALE
    scale=np.array([1.,1.,1.,1.,1.,1.])
    trace=[]
    def cb(q):
        trace.append(dict(pose=q*SCALE+CENTER,min_scaled=float(ine(q).min())))
    sol=log.run("SLSQP_lift_pose",tag,minimize,
                lambda q:float(np.sum(((q-z1)*scale)**2)+.06*np.sum((q-z0)**2)),
                z0,method="SLSQP",bounds=bounds,constraints={"type":"ineq","fun":ine},callback=cb,
                options=dict(maxiter=55,ftol=3.e-11,eps=1.e-8))
    pose=sol.x*SCALE+CENTER
    return pose,dict(status=int(sol.status),message=sol.message,nit=sol.nit,nfev=sol.nfev,
                     min_constraint=float(ine(sol.x).min()),start=x0,target=target,rise_m=rise,trace=trace,
                     result=detail(data(tuple(sol.x))))


def main():
    cfg,bundle=setup()
    paths=read("B_17节点初选及停点.json")
    a=read("A_共同起点与历史四端点回归.json")
    old=read("C_加密停点_初次同路径.json")
    log=Budget("C","5mm局部姿态延拓")
    result={}
    for side,record in paths.items():
        path_id=record["path_id"]
        r=old.get(side,{})
        if not r.get("C33_pass") or r.get("lift_pass"):
            continue
        trace=read(path_id+"_C33复核.json")
        home=trace[-1]
        history=a["endpoints"][side+"/air"]
        goal=np.asarray(history["pose"])
        start=np.asarray(home["pose"])
        z=dict(id=path_id)
        scans=[]
        fully_checked=None
        for rule in ("follow_target","follow_previous"):
            actual=[stamp(dict(home),z,"lift",0,0.)]
            actual[0]["lift_plan"]=rule
            for i,param in enumerate(np.linspace(0.,1.,9)[1:],1):
                param=float(param)
                last=actual[-1]
                step=.005*param
                target=start+(goal-start)*param if rule=="follow_target" else np.asarray(last["pose"])
                opt,meta=local(log,cfg,bundle,side,last["pose"],target,step,f"{path_id}/{rule}/{i}/posture")
                v=validate(log,cfg,bundle,side,opt,f"{path_id}/{rule}/{i}/finite pressure",zero=True,lift=step,
                   reference=np.asarray(last["pressure_grid_N"]),method="highs-ipm")
                stamp(v,z,"lift",i,param)
                v["lift_plan"]=rule
                v["lift_rule"]="continuous piecewise linear body and flat sole vertical translation; contact correction from adjacent pressure anchors"
                v["posture_optimization"]=meta
                if v["accepted"]:
                    v["anchors_pass"]=fixed_anchors(home,v,side,step)
                    v["neighbor_pass"]=branch_ok(last,v)
                    if not v["anchors_pass"] or not v["neighbor_pass"]:
                        v.update(accepted=False,issue="anchor_or_branch_transition")
                actual.append(v)
                print("lift",side,rule,i,v["accepted"],v.get("issue"),meta["result"].get("leg_excess_Nm"),
                      meta["result"].get("pitch_excess_Nm"),flush=True)
                if not v["accepted"]:
                    break
            scans.append(actual)
            if len(actual)==9 and actual[-1]["accepted"]:
                ext=midpoint_audit(cfg,bundle,side,actual,None)
                if all(q["accepted"] for q in ext):
                    dump(path_id+"_局部离地加密解析续接.json",ext)
                    fully_checked=actual
                    break
                dump(path_id+"_局部离地加密试案_"+rule+".json",ext)
        fixed=read(path_id+"_5mm离地短段.json")
        seen=[p for p in fixed+scans if p[0]["accepted"]]
        best=fully_checked or max(seen,key=lambda p:sum(q["accepted"] for q in p))
        found=bool(len(best)==9 and best[-1]["accepted"])
        d=dict(r,lift_pass=found,lift_last_mm=max(q["lift_m"] for q in best if q["accepted"])*1000.,
               lift_first_fail=None if found else best[-1]["issue"],lift_path=best[0].get("lift_plan"))
        if found and (HERE/(path_id+"_局部离地加密解析续接.json")).is_file():
            x=read(path_id+"_局部离地加密解析续接.json")
            d.update(lift_extra_pass=sum(q["accepted"] for q in x),lift_extra_coverage=len(x))
        dump(path_id+"_5mm离地局部重选.json",scans)
        result[side]=d
    dump("C_加密停点_短段延拓.json",result)


if __name__=="__main__":
    with n.free_roll_model():
        main()

