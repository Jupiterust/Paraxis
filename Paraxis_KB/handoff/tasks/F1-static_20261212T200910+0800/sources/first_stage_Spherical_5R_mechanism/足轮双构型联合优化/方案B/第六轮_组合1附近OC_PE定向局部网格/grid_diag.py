"""Pressure, ankle and active-angle diagnostics at locked representative geometries."""
from functools import lru_cache
from grid_core import *
from grid_screen import mapping
from scipy.optimize import minimize

MODES=dict(pressure80=(80.,50.,None),active49=(100.,49.,None),
           pitch21=(100.,50.,21.),pitch16=(100.,50.,16.),pitch12=(100.,50.,12.),pitch8=(100.,50.,8.),
           joint21=(80.,49.,21.),joint16=(80.,49.,16.),joint12=(80.,49.,12.),joint8=(80.,49.,8.))


def check(log,key,setup,cfg,recipe,event,side,x,lift):
    des,sc,feet,law,nt=setup
    st=c.pose_at(cfg,*setup,x,side,lift)
    geom=None if st is None else n.frame_data(st)
    bounds=MODES[recipe]
    if st is None:return dict(accepted=False,status="closure")
    z=st if side=="R" else dict(st,pressure_lowest_m=st["pressure_lowest_m"][::-1])
    base=s.strict(z,airborne_left=lift>0.)
    if base:return dict(status=base,accepted=False,geometry=geom)
    cap_kPa,window,pitch=bounds
    ang=np.asarray(geom["motor_angles_deg"]).ravel()
    over_deg=np.maximum(abs(ang)-window,0.)
    excess=[dict(axis=s.AXES[i],angle_deg=ang[i],needs_deg=over_deg[i])
            for i in range(len(ang)) if over_deg[i]>1e-7]
    if excess:return dict(status="diagnostic_angle_window",accepted=False,geometry=geom,excess=excess)
    k=0 if side=="R" else 1
    zero=event!="remaining"
    leg_cap=100. if zero else CAP
    mode=(("","E") if side=="R" else ("E","")) if zero else ("E","E")
    mat=n.build(st,des,mode,law,reference="local_CPE",mass=15.,method="body_only",cap=leg_cap)
    if mat is None:return dict(status="pressure_grid",accepted=False,geometry=geom)
    box=list(mat["bounds"])
    box[2:-1:3]=[(lo,hi*cap_kPa/100.) for lo,hi in box[2:-1:3]]
    mat=dict(mat,bounds=box)
    if pitch is not None:
        mat=j.constrain(mat,-mat["qF"],-mat["q"],(None,pitch))
    obj=None
    if not zero:
        obj=mat["force"][k,0,2].copy();obj[-1]=1e-6
    res=log.lp(key,mat,obj,method="highs-ds")
    if not res.success:
        return dict(status=int(res.status),accepted=False,geometry=geom,reason=res.message)
    q=s.detailed(st,mat,res.x,certificate=True)
    # The archived contact point metadata still uses the 100-kPa
    # reference to store geometric cell area. Only LP bounds changed.
    for cell in q["pressure_and_traction_certificate"]:
        cell["pressure_kPa"]=float(cell["force_N"][2])*100./cell["normal_cap_N"]
        cell["diagnostic_normal_cap_N"]=cell["normal_cap_N"]*cap_kPa/100.
    q["pressure_reporting_basis"]="original cell area; actual pressure in kPa"
    valid=(s.is_valid(q,False,leg_cap) and (not zero or max(abs(q["foot_load_N"][k]))<=1e-5)
       and (pitch is None or abs(np.asarray(q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()<=pitch+1e-7))
    margin=s.margins(q,dict(state=st),leg_cap)
    margin["pressure_kPa"]=cap_kPa-max(q["peak_pressure_kPa"])
    margin["diagnostic_active_deg"]=window-max(abs(ang))
    return dict(q,accepted=bool(valid),geometry=geom,margins=margin,
                unload_normal_N=q["foot_load_N"][k,2],leg_over_continuous_Nm=max(0.,q["peak_Nm"]-CAP),
                formal_zero_pass=bool(valid and zero and q["peak_Nm"]<=CAP+1e-7),
                nearest_pressure_limit_kPa=float(cap_kPa-max(q["peak_pressure_kPa"])))


def optimize_endpoint(log,key,setup,cfg,recipe,side,x,lift,calls_max=38):
    ds,sc,feet,law,nt=setup
    pressure,window,pitch=MODES[recipe]
    scale=search.BODY
    support=j.p.support_value(TOTAL_R())
    if pressure!=100.:
        # Same cells with individually scaled caps. F(N; f c)=f F(N/f; c).
        f=pressure/100.
        support=f*j.p.support_value(TOTAL_R()/f)
    support=support/TOTAL_R()
    k=1 if side=="R" else 0

    @lru_cache(maxsize=85)
    def geo(coord):
        st=c.pose_at(cfg,*setup,coord,side,lift)
        if st is None:return np.full(8,90.),np.full(9,-40.),np.full(4,-1.),np.full(len(search.dirs),-1.),np.full(2,50.)
        cg,gravity,foot,*_=s.load_setup(st)
        xy=search.coP_fixed(st,k,cg)
        forces=np.zeros((2,3));forces[k,2]=TOTAL_R()
        loc=np.r_[cg[:2],0.0]
        torque,*_=s.map_components(st,forces,np.cross(loc-st["E"],forces),gravity,foot)
        gon=s.geometry_values(st).copy()
        gon[3]-=(50.-window+2e-7)/3.
        g=n.gravity_axis(st,.18); g[k]+=np.einsum("ij,ij->i",st["axes"][k],np.cross(loc-st["base"][k],forces[k]))
        return torque.ravel(),gon,np.r_[xy-s.FOOT_LIMITS[0],s.FOOT_LIMITS[1]-xy],support-search.dirs@xy,-g[:,1]

    def constraints(z):
        tau,geo_lim,cop,normals,pit=geo(tuple(z[:6]*scale+s.E0))
        return np.r_[geo_lim,cop/.025,(normals-2e-8)/.025,z[-1]-tau/20.,z[-1]+tau/20.,
                     (pitch-abs(pit))/5. if pitch is not None else []]
    bound=np.vstack(((s.BOUNDS-s.E0[:,None])/scale[:,None],[0.,5.]))
    first=np.r_[(np.asarray(x)-s.E0)/scale, max(abs(geo(tuple(x))[0]))/20.+.025]
    first=np.clip(first,bound[:,0],bound[:,1])
    fit=log.run("SLSQP_diagnostic_single_support",key,minimize,lambda z:z[-1],first,method="SLSQP",
        bounds=bound,constraints={"type":"ineq","fun":constraints},
        options={"maxiter":calls_max,"ftol":3e-10,"eps":1e-8})
    return fit.x[:6]*scale+s.E0,dict(status=int(fit.status),iterations=fit.nit,maximum_iterations=calls_max,
              nfev=fit.nfev,minimum_constraint=float(constraints(fit.x).min()),message=fit.message,estimated_peak_Nm=fit.x[-1]*20.)


def TOTAL_R():
    return 15.*9.81


def run():
    picked=read("代表点及诊断初值登记.json");cfgs=config_map(); main=mapping()
    log=Ledger("diag","单因素和联合裕量")
    with n.free_roll_model():
        for key in picked["ids"]:
            cfg=cfgs[key]
            setup=c.case_setup(cfg)
            with log.at(key):
                for side in ("R","L"):
                    for evt in EVENTS:
                        supplier=main[key][evt]["proof_"+side]
                        if supplier is None:
                            append("代表点诊断逐案.jsonl",dict(id=key,side=side,event=evt,stage="fixed",
                                                          trials_skipped=7,status="no_source_pose"))
                            continue
                        x=supplier["pose"];lift=supplier["raise_m"]
                        for recipe in list(MODES)[:7]:
                            case=check(log,f"{key}/{side}/{evt}/{recipe}",setup,cfg,recipe,evt,side,x,lift)
                            append("代表点诊断逐案.jsonl",dict(id=key,side=side,event=evt,condition=recipe,limits=MODES[recipe],
                                       pose=x,source=supplier["method"],stage="fixed",raise_m=lift,result=case))
            print(key,"fixed diagnostics",log.count,flush=True)
        key=picked["lead"];cfg=cfgs[key];setup=c.case_setup(cfg)
        plans=[(side,event,recipe) for event in ("ground","air") for recipe in ("joint21","pressure80","active49")
                                      for side in ("R","L")]
        store("代表点诊断重选登记.json",dict(id=key,order=plans,max_iterations=38,
                mid="additional combined Pitch caps of 16/12/8 on joint21 same pose in descending order, subject to package"))
        with log.at(key):
            for side,evt,recipe in plans:
                if log.count+2>log.limit:break
                supplier=main[key][evt]["proof_"+side]
                if not supplier:continue
                pose,outer=optimize_endpoint(log,f"{key}/{evt}/{side}/{recipe}/search",setup,cfg,recipe,side,
                                              supplier["pose"],supplier["raise_m"])
                out=check(log,f"{key}/{evt}/{side}/{recipe}/reselect",setup,cfg,recipe,evt,side,pose,supplier["raise_m"])
                append("代表点诊断逐案.jsonl",dict(id=key,side=side,event=evt,condition=recipe,limits=MODES[recipe],
                    pose=pose,source=supplier["method"],stage="reselected",raise_m=supplier["raise_m"],result=out,outer=outer))
                if evt=="ground" and log.count<log.limit:
                    r=check(log,f"{key}/remaining/{side}/{recipe}/reselect",setup,cfg,recipe,"remaining",side,pose,0.)
                    append("代表点诊断逐案.jsonl",dict(id=key,side=side,event="remaining",condition=recipe,
                          limits=MODES[recipe],pose=pose,source="reselected single-support posture; bilateral load under formal leg cap",
                          stage="reselected",raise_m=0.,result=r))
                print(key,side,evt,recipe,out["status"],out.get("peak_Nm"),flush=True)
            for recipe in ("joint16","joint12","joint8"):
                # Representative joint cases only; a failed weaker simultaneous
                # limit is a valid nested failure at exactly the same posture.
                arr=[q for q in lines("代表点诊断逐案.jsonl") if q.get("id")==key and q.get("condition")=="joint21" and
                    q["stage"]=="reselected" and q["event"]=="ground"]
                for row in arr:
                    side=row["side"];lift=row["raise_m"];evt=row["event"];pose=row["pose"]
                    if log.count>=log.limit:break
                    out=check(log,f"{key}/{evt}/{side}/{recipe}/paired",setup,cfg,recipe,evt,side,pose,lift)
                    append("代表点诊断逐案.jsonl",dict(id=key,side=side,event=evt,condition=recipe,limits=MODES[recipe],
                           pose=pose,source="reselected joint21 same pose",stage="fixed_at_joint21",raise_m=lift,result=out))
    print("diagnostic total",log.count,flush=True)


if __name__=="__main__":run()

