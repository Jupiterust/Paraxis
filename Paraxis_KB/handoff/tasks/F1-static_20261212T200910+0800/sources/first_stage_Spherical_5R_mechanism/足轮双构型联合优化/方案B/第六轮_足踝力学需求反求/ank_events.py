"""Suspended-sole equilibrium and independently attainable wheel event snapshots."""
from ank_common import *
from ank_contact import evaluate
from scipy.optimize import minimize
import paraxis_round5_final as final5


def air_rotation(v,leg,angles):
    return chart_of(v)["rot"][leg]@m.ankle.REST[leg].T@Rotation.from_euler("XYZ",[*angles,0.]).inv().as_matrix()


def airborne(st,top,laws,neutral,j,mass=.18):
    ankle=m.ankle.OPTIONS[1 if top==TOPO[0] else 4]
    ref,_=m.foot.reference(chart_of(st),laws)
    rest=laws[j].rest+ref[j]-neutral[j]-m.ankle.STAND_PITCH[j]
    k=laws[j].stiffness
    E=st["E"][j]
    def details(angle):
        R=air_rotation(st,j,angle)
        v=np.tile(np.r_[angle,0.],(2,1))
        ax,base,delta=m.ankle.axes_and_offset(v,ankle)
        origin=E-R@delta[j]
        cm=origin+R@FOOT_CG
        force=np.array([0.,0.,-mass*G])
        arms=cm-origin-base[j]@R.T
        g=np.einsum("ij,ij->i",ax[j]@R.T,np.cross(arms,force))
        h=(d.CORNERS@R.T+origin)[:,2].min()
        U=.5*k*(angle[1]-rest)**2+mass*G*cm[2]
        return U,origin,R,cm,g,h
    return details,rest,k


def settle(st,top,laws,neutral,j,ledger,key,mass=.18):
    geom,rest,k=airborne(st,top,laws,neutral,j,mass)
    xmax=np.deg2rad([30.,110.])
    if "air"==ledger.package:
        points=[np.clip(st["angles"][j,:2],-xmax,xmax),np.clip([0.,rest],-xmax,xmax)]
    else:
        points=[np.clip([0.,rest],-xmax,xmax)]
    fits=[ledger.run("bounded energy minimization",f"{key}/{i}",minimize,
                     lambda x:geom(x)[0],p,method="L-BFGS-B",bounds=list(zip(-xmax,xmax)),
                     options={"ftol":1e-13,"gtol":2.e-8,"maxiter":105}) for i,p in enumerate(points)]
    opt=min(fits,key=lambda r:r.fun)
    x=opt.x
    U,origin,R,cm,g,h=geom(x)
    eps=1.e-4
    D=np.eye(2)*eps
    hess=np.array([[(geom(x+u+v)[0]-geom(x+u-v)[0]-geom(x-u+v)[0]+geom(x-u-v)[0])/(4*eps**2)
                    for v in D] for u in D])
    grad=np.array([(geom(x+a)[0]-geom(x-a)[0])/(2*eps) for a in D])
    at_limit=bool(np.any(abs(x)>=xmax-1e-5))
    eig=np.linalg.eigvalsh(hess)
    return dict(leg="LR"[j],angles_deg=np.rad2deg(x),spring_rest_pitch_deg=np.rad2deg(rest),
                spring_pitch_Nm=k*(x[1]-rest),gravity_axis_Nm=g,locked_yaw_reaction_Nm=-g[2],
                physical_equilibrium_required_on_foot_Nm=-g,energy_hessian_eig=eig,gradient=grad,
                locally_restoring=bool(max(abs(grad))<2e-5 and eig.min()>0 and not at_limit),
                at_search_bound=at_limit,solver_status=int(opt.status),sole_gap_mm=1000.*h,
                foot_cg_m=cm,sole_origin_m=origin,sole_rotation=R,
                flight_allowed=bool(h>=-5.e-5 and not at_limit),
                test_roll_range_deg=[-30.,30.],test_pitch_range_deg=[-110.,110.],
                conditional_stop_axis_Nm=-g-np.array([0.,k*(x[1]-rest),0.]) if at_limit else None)


def air():
    ledger=Ledger("air","零载")
    cfg=book()
    laws,neutral=d.setup()
    for (case,top),(_,rows) in select_archive().items():
        where=(0,8,16) if case==PRIMARY else (0,16)
        for i in where:
            des,sc,feet,st=known_pose(rows[i],cfg[case],top,laws,neutral)
            side=(0,1) if case==PRIMARY else (0,)
            for j in side:
                val=settle(st,top,laws,neutral,j,ledger,f"{case}/{top}/{i}/{j}")
                stream("零载回位逐姿态.jsonl",dict(case=case,topology=top,frame=i,**val,
                       evidence="zero-load at this leg posture; not a verified lift or landing sequence",
                       archived_source=rows[i]["path_id"]))
    print("air",ledger.count,flush=True)


def forward_state(des,sc,x,top,laws,neutral):
    angles=x[:4].reshape(2,2)
    q=np.stack((angles,np.full_like(angles,np.pi/2)),axis=-1)
    orientation=np.stack([Rotation.from_euler("y",v).as_matrix() for v in x[6:8]])
    return archived_fixed_axes(des,sc,q,[0.,0.,x[4]],Rotation.from_euler("y",-x[5]).as_matrix(),
                               x[5],orientation,top,laws,neutral)


def endpoint_guess(des,sc,start):
    base=m.flat_endpoints(des,sc)
    if not base:
        return None
    state,gap=base[0]
    x=np.r_[state["q"][:,:,0].ravel(),.45,0.,0.,0.]
    return x


def geometry_event(event,des,sc,start,end,top,laws,neutral,ledger,key):
    # Positional event constraints only, later tested with true pressure LP.
    # Retain the R6-2A coordinates and evaluate each wheel event in isolation.
    pattern={"W_zero":("EW","E"),"A_zero":("EWA","E"),
             "A_5N":("WA","E"),"W_terminal":("WA","WA")}[event]
    base=np.r_[start["st"]["q"][:,:,0].ravel(),.8,0.,0.,0.]
    levels=(.32,.57,.79) if event!="W_terminal" else (1.,)
    legal=[]
    def err(s,mode):
        gaps=list(s["pressure_lowest_m"])
        values=[]
        unmet=[]
        for j,tag in enumerate(mode):
            values.append(gaps[j] if "E" in tag else min(gaps[j]-(.02 if event=="W_terminal" else .005),0.))
            for k,w in enumerate("WA"):
                gap=s["wheel_gaps"][j,k]
                values.append(gap if w in tag else min(gap-.001,0.))
                unmet.append(abs(gap) if w in tag else max(0.,.001-gap))
        return np.asarray(values)
    def residual(x):
        s=forward_state(des,sc,x,top,laws,neutral)
        if s is None: return np.full(27,5.)
        e=err(s,pattern)
        by_angle=np.maximum(abs(s["motor_deg"])-50.,0.)/1000.
        alt=np.r_[np.maximum(abs(s["angles"][:,2])-np.deg2rad(.05),0.)/10,
                  np.maximum(abs(s["angles"][:,0])-np.pi/6,0.)/10]
        return np.r_[e,by_angle,alt,.0006*(x-base),max(.007-s["st"]["xyz"][:,:3,2].min(),0.)]
    if end is None: return None,pattern,{"status":"no_archive_wheel_end_root"}
    for i,u in enumerate(levels):
        x=(1-u)*base+u*end
        if event=="W_terminal":
            s=forward_state(des,sc,x,top,laws,neutral)
            legal.append((float(np.max(abs(err(s,pattern)))),x,0))
            continue
        # bounds keep stance strictly off the unknown mechanical branch.
        fit=ledger.run("wheel snapshot kinematic search",f"{key}/{i}",least_squares,residual,x,
                        bounds=([-2.4,-.35,-2.4,-.35,.34,-.36,-1.3,-1.3],
                                [.30,2.5,.30,2.5,.81,.36,1.3,1.3]),
                        max_nfev=44,ftol=2e-8,xtol=2e-8,gtol=2e-8)
        s=forward_state(des,sc,fit.x,top,laws,neutral)
        if s is not None:
            legal.append((float(np.max(abs(err(s,pattern)))),fit.x,int(fit.status)))
    if not legal: return None,pattern,{"status":"no_candidate"}
    gap,x,status=min(legal,key=lambda x:x[0])
    st=forward_state(des,sc,x,top,laws,neutral)
    act=float(max(abs(st["motor_deg"])))
    invalid=gap>5e-5 or act>50.+1e-6 or abs(st["angles"][:,2]).max()>np.deg2rad(.05)+1e-8
    return st,pattern,dict(status="geometry_gap_or_window" if invalid else "isolated_geometry",
                          optimizer_status=status,max_contact_gap_mm=1000.*gap,active_deg=act,
                          constructed_pose_parameters=x)


def wheel():
    laws,neutral=d.setup()
    ledger=Ledger("wheel","切换")
    src=select_archive()
    for name in CASES:
        case=book()[name]
        for top in TOPO:
            design,sc,feet,start=known_pose(src[name,top][1][0],case,top,laws,neutral)
            end=endpoint_guess(design,sc,start)
            events=("W_zero","A_zero","A_5N","W_terminal") if name==PRIMARY else ("W_terminal",)
            for event in events:
                bounds=([(0,1,0.)] if event=="W_zero" else [(0,2,0.)] if event=="A_zero" else
                        [(0,2,5.)] if event=="A_5N" else [(0,2,10.),(1,2,10.),(0,1,0.001),(1,1,0.001)])
                st,mode,check=geometry_event(event,design,sc,start,end,top,laws,neutral,ledger,f"{name}/{top}/{event}")
                val=dict(case=name,topology=top,event=event,direction="forward isolated",
                         geometry=check,mode=mode)
                if st is not None:
                    val.update(frame_data(st))
                    val["housing_and_link_clearance"]="no candidate native sweep; review OC/CPE, OD/DP, DP/CPE, C/aux and sole"
                    if check["status"]=="isolated_geometry":
                        # Air-foot residual is a separate law/stop requirement.
                        out=evaluate(name,top,design,st,laws,ledger,f"{name}/{top}/{event}/load",mode=mode,
                                     targets=bounds,fit_archived=True,
                                     evidence="isolated geometry and static allocation; contact approach and reverse not connected")
                        val["pressure_and_torque_polytope"]=out["refs"]
                        val["air_sole_equilibria"]=[settle(st,top,laws,neutral,j,ledger,f"{name}/{top}/{event}/air{j}")
                                                    for j,tags in enumerate(mode) if "E" not in tags]
                stream("切换候选逐事件.jsonl",val)
    historic_switch(ledger,laws,neutral)
    print("wheel",ledger.count,flush=True)


def historic_switch(ledger,laws,neutral):
    name="N0372_400_400"
    dsn,sc,_=a.from_case(book()[name])
    source=read_csv(E/"E2_45_level_0_41_逐帧.csv")
    c394=read_csv(B/"B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv")
    rows=[]
    for label,data,ids in (
        ("450_ideal",source,[0,100,213,233,254,255,256,264,296,337,356,377,378,393]),
        ("394_legacy_C2",c394,[0,159,438,793,794,1089])):
        for step in ids:
            row=data[step]
            q=np.deg2rad([[[float(row[f"q_{j}{k}"]),float(row[f"theta_{j}{k}_deg"])] for k in (1,2)] for j in "LR"])
            h=float(row["height_mm"])*.001
            p=np.deg2rad(float(row["pitch_deg"]))
            foot_world=np.deg2rad([float(row[f"{j}_foot_world_deg"]) for j in "LR"])
            orient=Rotation.from_euler("y",-foot_world).as_matrix()
            mode=tuple(row[f"{j}_mode"] for j in "LR")
            for top in TOPO:
                st=archived_fixed_axes(dsn,sc,q,[0.,0.,h],Rotation.from_euler("y",-p).as_matrix(),p,orient,top,laws,neutral)
                if st is None: continue
                out=dict(case=name,branch=label,frame=step,event=row["stage"],mode=mode,h_mm=h*1000,
                         top=top,evidence="historical math posture, no claim of new contact or physical feasibility",
                         **frame_data(st))
                out["archived_contact_forces_N"]=[[[float(row.get(f"{j}{k}_F{s}_N",0) or 0.) for s in "xyz"]
                                                  for k in "EWA"] for j in "LR"]
                out["archived_peak_motor_Nm"]=max(abs(float(row[f"M{i}_Nm"])) for i in range(1,9))
                # Reduced validation remains qualified as a transplant of current assumptions.
                if step in (100,159,254,255,393,1089):
                    mat=build(st,dsn,mode,laws)
                    if mat is not None:
                        out["current_reference_static_envelope"]=support(mat,ledger,f"{label}/{step}/{top}",
                                                                         axis_dirs((0,1,3,4)))
                rows.append(out)
                stream("历史切换逐事件.jsonl",out)
    indexes=[(r["branch"],r["frame"],r["top"],r["mode"],r["event"]) for r in rows]
    tab("正逆切换证据索引.csv",[dict(direction="forward_archive",
        branch=r[0],frame=r[1],topology=r[2],contact_mode=r[3],event=r[4],
        evidence="sampled source archive") for r in indexes]+[dict(direction="reverse_reference_order",
        branch=r[0],frame=r[1],topology=r[2],contact_mode=r[3],event=r[4],
        evidence="archive event order only, no independent reverse dynamics or reacquisition") for r in reversed(indexes)])


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("package",choices=("air","wheel"))
    with free_roll_model():
        globals()[p.parse_args().package]()