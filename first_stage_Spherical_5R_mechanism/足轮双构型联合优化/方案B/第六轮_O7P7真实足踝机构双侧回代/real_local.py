"""One frozen-hardware local continuation with finite-pressure acceptance."""
from functools import lru_cache
from scipy.optimize import minimize
from real_path import *
from real_replay import sample_frames

POSE_SCALE=np.asarray(s.COORD_SCALE)
LOAD_SCALE=np.array([1.,.15,.06])
SCALE=np.r_[POSE_SCALE,LOAD_SCALE]
CENTER=np.r_[s.E0,[0.,0.,0.]]
LOCAL=np.array([.015,.020,.050,.045,.035,.025])
NORMALS=u.t.search.dirs
HULL=.8*u.t.j.p.support_value(TOTAL/.8)/TOTAL


def surrogate(cfg,bundle,spec,frame,body,w=None):
    side=frame["side"]; k=u.support(side)
    st=u.state(cfg,bundle,side,body,frame["lift_m"])
    if st is None:
        return None
    st1,hw=local_state(st,spec)
    law_value=law(st1,spec)
    cg,g,foot,*_=s.load_setup(st1)
    xy=st1["stance"][:,:2]
    if frame["zero"]:
        share=np.eye(2)[k]
        m_foot0=share[0]*(cg[:2]-xy[0])
    else:
        share=[w[0],1.-w[0]]
        m_foot0=np.asarray(w[1:])
    mm=cg[:2]-np.asarray(share)@xy
    footmom=np.array([m_foot0,mm-m_foot0])
    F=np.zeros((2,3))
    F[:,2]=TOTAL*np.asarray(share)
    contact=np.c_[xy,np.zeros(2)]
    moments=TOTAL*np.c_[footmom[:,1],-footmom[:,0],np.zeros(2)]
    moment_E=np.cross(contact-st1["E"],F)+moments
    motors,*_=s.map_components(st1,F,moment_E,g,foot)
    motors=motors.ravel()-hw["extra_power_Jacobian_Nm"]
    phys=-(n.gravity_axis(st1,.18)+hw["extra_ankle_gravity_projection_Nm"]+
               np.einsum("lij,lij->li",st1["axes"],
               np.cross(contact[:,None]-st1["base"],F[:,None])+moments[:,None]))
    gp=s.geometry_values(st1).copy()
    gp[3]-=1./3.
    roll_limit=spec["passive_capacity_Nm"][0]
    pp=phys[:,0]-law_value["provided_passive_Nm"][:,0]
    shp=np.asarray(share)[:,None]
    pp0=law_value["provided_passive_Nm"][:,0]
    # Use a conservative finite-pressure resultant hull computed at full support.
    cp=np.r_[(footmom-shp*s.FOOT_LIMITS[0]).ravel(),
             (shp*s.FOOT_LIMITS[1]-footmom).ravel(),
             (shp*HULL-footmom@NORMALS.T).ravel()]/.03
    active_on=phys[:,1]
    vals=np.r_[gp[0:3],gp[3]-.00002,gp[4:],(11.15996-motors)/3.,(11.15996+motors)/3.,
               (15.99995-active_on)/4.,(15.99995+active_on)/4.,
               (.01995-pp)/.05,(.01995+pp)/.05,
               (roll_limit-abs(pp0))/.15,law_value.get("cam_margin",.05)/.002,cp]
    return dict(values=vals,motor=motors,ankle=phys,occupancy=pp,pressure_subsystem=cp,
                share=share,body=body,local_law=law_value,figure=st1)


def scheduled_share(f,last=None):
    a=np.asarray(f["foot_load_N"])
    h=np.asarray(f["state"]["stance_reference_m"])
    p=f["CoP_world_m"][0]
    first=a[0,2]/TOTAL
    w=first*(np.asarray(p)[:2]-h[0,:2]) if p is not None else np.zeros(2)
    if last is not None:
        # Preserve archived progression as a soft goal; the exact anchor
        # forces come from continuation certificate.
        w=.80*w+.20*first*np.array([-.04,0.])
    return np.r_[first,w]


def local_one(log,cfg,bundle,spec,frame,initial,source_next,waterfall,search_id):
    endpoint=frame["zero"]
    pose=np.asarray(frame["pose"])
    center=CENTER[:6] if endpoint else CENTER
    scale=SCALE[:6] if endpoint else SCALE
    bounds=np.c_[np.maximum(s.BOUNDS[:,0],pose-LOCAL),np.minimum(s.BOUNDS[:,1],pose+LOCAL)]
    if not endpoint:
        bounds=np.vstack([bounds,[0.,1.],[-.15,.025],[-.045,.045]])
    lo,hi=((bounds-center[:,None])/scale[:,None]).T
    aim_pose=.8*pose+.2*np.asarray(source_next)
    xgoal=aim_pose if endpoint else np.r_[aim_pose,waterfall]
    xref=np.asarray(initial) if endpoint else np.r_[initial,waterfall]
    xgoal=(xgoal-center)/scale
    x0=np.clip((xref-center)/scale,lo,hi)
    and_size=9+16+4+4+2+1+8+2*len(HULL)
    traces=[]
    @lru_cache(maxsize=90)
    def evaluation(key):
        k=np.asarray(key)*scale+center
        return surrogate(cfg,bundle,spec,frame,k[:6],None if endpoint else k[6:])
    def constraints(key):
        v=evaluation(tuple(key))
        return np.full(and_size,-99.) if v is None else v["values"]
    def step(z):
        traces.append(dict(body=(z*scale+center)[:6],minimum_margin=float(min(constraints(z)))))
    fit=log.run("SLSQP_local_frozen_mechanical_law",search_id,minimize,
                lambda z:float(np.sum((z-xgoal)**2)+.08*np.sum((z-x0)**2)),x0,method="SLSQP",
                bounds=np.c_[lo,hi],constraints={"type":"ineq","fun":constraints},callback=step,
                options=dict(maxiter=45,ftol=4.e-10,eps=1.e-8))
    v=evaluation(tuple(fit.x))
    return (fit.x*scale+center)[:6],dict(iterations=fit.nit,status=int(fit.status),message=fit.message,
          evaluations=fit.nfev,minimum_constraint=float(min(constraints(fit.x))),trace=traces,
          resultant_source=None if v is None else {k:z for k,z in v.items() if k!="figure"})


def main():
    sp={h["id"]:h for h in specs()}
    old=read("III_归档路径双侧判定及最长前缀.json")
    routes=final_paths()
    cfg,bundle=u.setup()
    key="AP2-CAM"
    name="AP2CAM-local"
    if all(t["main_pass"] for t in old[key].values()):
        dump("III_有限重选未启动.json",dict(reason="AP2-CAM already passed fixed B17 both sides"))
        return
    if min((r["main_ok_frames"] for r in old[key].values()),default=0)<2:
        dump("III_有限重选未启动.json",dict(reason="no nearby registered candidate anchor beyond common E0"))
        return
    spec=sp[key]
    lp=Ledger("path","唯一候选局部重选")
    solutions={}
    dump("III_有限重选登记.json",dict(candidate=key,id=name,selection="priority active Pitch and local cam has small endpoint Roll equilibrium gap; compare only this frozen kit",
        both_side_call_max=90,per_side=45,
        bounds_after_archive=np.asarray(LOCAL),declared_coordinate_order=["x","y","Roll","Pitch","Yaw","height"],
        seed_order=["same previous passing pose extrapolation","archived pose as alternate"],maxiter=45,
        terminal_formula="known single-support wrench computed from updated mass; pressures subsequently verified with original model LP",
        interpolation="piecewise linear on the altered intervals with foot contacts fixed"))
    for side,route in routes.items():
        start_calls=lp.count
        last_old=read(f"{key}_{side}_归档路径逐帧.json")
        source=route["B"]
        main=[dict(v,new_path_id=name) for v in last_old["main"] if v["accepted"]]
        stop=len(main)
        lift=[]
        r0=main[-1]
        for i in range(stop,17):
            if lp.count-start_calls>40:
                break
            f=source[i]
            previous=main[-1]
            drift=np.asarray(f["pose"])-np.asarray(source[i-1]["pose"])
            p=previous["pose"]+drift
            ref=np.asarray(previous["ground_grid_N"])+np.asarray(f["pressure_grid_N"])-source[i-1]["pressure_grid_N"]
            start=[p,np.asarray(f["pose"])]
            all_v=[]
            for k,seed in enumerate(start):
                pose,data0=local_one(lp,cfg,bundle,spec,f,seed,f["pose"],scheduled_share(f,previous),
                                           f"{key}/{side}/repair_{i}/{k}/posture")
                z=evaluate(lp,cfg,bundle,f,spec,"actual",reference=ref,original_pose=pose,
                           label=f"{key}/{side}/repair_{i}/{k}/actual")
                z.update(local_optimizer=data0,new_path_id=name)
                if z["accepted"]:
                    z["connection_pass"],z["difference_vs_prev"]=neighbors(main[0],previous,z)
                    if not z["connection_pass"]:
                        z.update(accepted=False,issue="anchor_or_branch_jump")
                emit("III_局部重选逐次节点.jsonl",short(z))
                all_v.append(z)
                if z["accepted"]:
                    break
            result=all_v[-1]
            main.append(result)
            print("local",key,side,i,result["accepted"],result["issue"],result["local_optimizer"]["minimum_constraint"],flush=True)
            if not result["accepted"]:
                break
        if validated_path(main) and len(main)==17 and lp.count-start_calls+8<=45:
            lift=track_lift(cfg,bundle,spec,route,main,lp)
        sm=route_summary(main,lift)
        sm.update(changed_nodes_start=stop,local_calls=lp.count-start_calls,starting_anchor=short(r0))
        assert lp.count-start_calls<=45
        solutions[side]=sm
        dump(f"{key}_{side}_局部重选逐帧.json",dict(main=main,lift=lift,summary=sm))
    dump("III_一次局部重选判定.json",dict(candidate=key,id=name,sides=solutions))


if __name__=="__main__":
    with n.free_roll_model():
        main()

