"""Bounded event-path search with physical force checks and explicit stops."""
from collections import Counter
from functools import lru_cache
import argparse
from hashlib import sha256
import json

import numpy as np
from scipy import sparse
from scipy.spatial.transform import Rotation

from r62_catalog import HERE, dump, load, write_csv
import r62_model as m

EVENTS = {0:"E0",16:"E1",40:"E2",48:"E3_zero",56:"E3",72:"E4",80:"E5"}
SEGMENT_TIMES = (2.,1.5,1.5,3.,1.)
T0 = np.r_[np.linspace(0,2,17),np.linspace(2,3.5,25)[1:],
           np.linspace(3.5,5.,17)[1:],np.linspace(5.,8.,17)[1:],np.linspace(8.,9.,9)[1:]]
TOPOS = ("common_C2","offset14_C2")
POSE_BOUNDS = ((-.28,.30),(-.35,.35),(-.52,.52),(-.26,.26),(-.12,.12),(.64,.86))
FOOT_SHAPE = "original"
ROLL_ANGLE = .75
STANCE = np.eye(3)[None].repeat(2,axis=0)
CORNERS = np.array([[x,y,-.05] for x in (-.150,.030) for y in (-.05,.05)])
CONSENSUS_FX = 220.   # N/s, numerical force-ramp trial on the declared time basis.
ANKLE_YAW = np.deg2rad(.05)
MOMENT_TOL = .020
TRIES = (
    ("common_C2",50.,10.,.038, .238, -.226, .144, .80, .100),
    ("offset14_C2",50.,10.,.000, .20, -.16, .05, .79, .100),
    ("common_C2",45.,5.,-.055, .18, -.15, .0, .80, .100),
    ("offset14_C2",50.,10.,-.075, .22, -.20, -.075, .76, -.100),
    ("common_C2",50.,10.,.030, .24, -.24, .06, .75, -.100),
    ("common_C2",50.,10.,-.065, .23, -.17, -.10, .80, .160),
)

def setup():
    return m.e3.references()

def frame_basis(g):
    v=g["points"][:,:,3]-g["points"][:,:,0]
    v/=np.linalg.norm(v,axis=-1,keepdims=True)
    y=-g["norm"]
    return np.stack((v,y,np.cross(v,y)),axis=-1)

def joint_angles(frames,orientation):
    return Rotation.from_matrix(orientation.transpose(0,2,1)@frames@m.ankle.REST.transpose(0,2,1)).as_euler("XYZ")

def best_yaw_twists(design,sc,body,targets,orientation):
    # The installed yaw has to stay locked. On a fixed circle root, the leg
    # frame rotates about O–E, so its yaw equation is a first harmonic.
    z=np.array([*body[:5],0.,0.])
    repeat=np.repeat(z[None],3,axis=0)
    shift=.23
    repeat[1,5:]=shift
    repeat[2,5:]=-shift
    g=m.geo.geometry(design,repeat,sc,targets,mark_only=True)
    R=orientation.transpose(0,2,1)@frame_basis(g)@m.ankle.REST.transpose(0,2,1)
    f=R[:,:,0,1]
    A=(f[0]-.5*(f[1]+f[2]))/(1-np.cos(shift))
    B=(f[1]-f[2])/(2*np.sin(shift))
    c=f[0]-A
    amp=np.hypot(A,B)
    theta=np.arctan2(B,A)
    out=[]
    for j in range(2):
        if amp[j]<1e-9:
            out.append(0.)
            continue
        r=np.arccos(np.clip(-c[j]/amp[j],-1.,1.))
        candidates=(np.array([theta[j]+r,theta[j]-r,0.,-ROLL_ANGLE,ROLL_ANGLE])+np.pi)%(2*np.pi)-np.pi
        acceptable=candidates[abs(candidates)<=ROLL_ANGLE+1e-9]
        # If there is more than one solution, the root nearest the neutral
        # installation is the scope of this specific local path family.
        error=abs(A[j]*np.cos(acceptable)+B[j]*np.sin(acceptable)+c[j])
        out.append(float(acceptable[np.argmin(error+1e-6*abs(acceptable))]))
    return np.array(out)

def state(design,sc,body,sole,orientation,topology,laws,neutral):
    sc=m.replace(sc,height=float(body[5]))
    ank=m.ankle.OPTIONS[1 if topology=="common_C2" else 4]
    off=np.zeros((2,3))
    try:
        for _ in range(1 if ank.offset_m==0. else 4):
            tips=sole+off
            psi=best_yaw_twists(design,sc,body,tips,orientation)
            pose=np.r_[body[:5],psi]
            g=m.stance_geometry(design,sc,pose,tips)
            if g is None:
                return None
            a=joint_angles(frame_basis(g)[0],orientation)
            axis,orig,local_offset=m.ankle.axes_and_offset(a,ank)
            off=np.einsum("lij,lj->li",orientation,local_offset)
        axes=np.einsum("lij,lkj->lki",orientation,axis)
        base=sole[:,None]+np.einsum("lij,lkj->lki",orientation,orig)
        st=m.geo.state(design,g,sc)
        E=st["xyz"][:,3]
        error=float(max(abs(E-sole-off).ravel()))
        cg_arm=sole+np.einsum("lij,j->li",orientation,m.ankle.FOOT_CG)-E
        # Remove the legacy nominal foot offset, then move the foot CM to
        # the current sole-frame location; leave the 15 kg mass ledger intact.
        st["cg"]+=(.18/15.)*np.sum(cg_arm-m.ankle.FOOT_CG,axis=0)
        chart=dict(xyz=st["xyz"],hip=st["hip"],j=st["J"],rot=frame_basis(g)[0],
                   angle=st["angle"],angular=st["AA"],pitch=body[3])
        r,dr=m.foot.reference(chart,laws)
        spring=np.array([[-ank.k_roll*a[j,0],
                    -cfg.stiffness*(a[j,1]+m.ankle.STAND_PITCH[j]-cfg.rest-(r[j]-neutral[j]))]
                    for j,cfg in enumerate(laws)])
        actual_g_mom=np.cross(sole[:,None]+np.einsum("lij,j->li",orientation,m.ankle.FOOT_CG)[:,None]-base,
                              m.ankle.WEIGHT)
        goal=spring-np.einsum("lki,lki->lk",axes[:,:2],actual_g_mom[:,:2])
        extra=np.zeros(8)
        for j in range(2):
            weight_arm=np.cross(cg_arm[j],m.ankle.WEIGHT)
            extra[4*j:4*j+4]=st["dec"][j]@(st["AA"][j].T@weight_arm-spring[j,1]*dr[j])
        main,aux=m.wheel_contacts(st,design)
        heights=np.array([[min(main[j][:,2]),min(aux[j][:,2])] for j in range(2)])
        lowest=np.array([min((CORNERS@orientation[j].T+sole[j])[:,2]) for j in range(2)])
        ang=np.rad2deg(st["phase"])
        return dict(st=st,E=E,angles=a,axes=axes,base=base,goal=goal,extra=extra,
                    motor_deg=ang,theta_deg=np.rad2deg(st["q"][:,:,1]),
                    pressure_lowest_m=lowest,wheel_gaps=heights,closure_m=error,
                    drive_window=sc.drive_window,theta_window=sc.theta,stance=sole,
                    orientation=orientation,mode_topology=topology,body=np.asarray(body),
                    stand_W_DP_mm=float(g["wheel_dp_mark_m"][0]*1000),
                    projected_other_mm=float(g["error"][0,3]*1000),
                    theta_phi=np.rad2deg(st["q"][:,:,::-1]).tolist())
    except (ValueError, FloatingPointError, np.linalg.LinAlgError, ZeroDivisionError):
        return None

def clean_geometry(s,mode):
    if s is None:
        return "lower_or_upper_closure"
    if s["closure_m"]>m.TOL:
        return "ankle_position_closure"
    if max(abs(s["angles"][:,2]))>ANKLE_YAW+1.e-8 or max(abs(s["angles"][:,0]))>np.pi/6+1.e-8:
        return "ankle_axis_range"
    if max(abs(s["motor_deg"])) > s["drive_window"]+1.e-6 or np.max(abs(s["theta_deg"]-90.))>s["theta_window"]+1.e-6:
        return "mathematical_angle_window"
    if min(s["pressure_lowest_m"]) < -m.TOL or np.min(s["wheel_gaps"]) < -m.TOL:
        return "ground_nonpenetration"
    for j,tags in enumerate(mode):
        for k,tag in enumerate("WA"):
            z=s["wheel_gaps"][j,k]
            if tag in tags and abs(z)>m.TOL:
                return "wheel_contact_gap"
            if tag not in tags and z<=m.TOL:
                return "wheel_contact_event_earlier_than_planned"
    if min(s["st"]["xyz"][:,:3,2].ravel())<.007-m.TOL:
        return "link_ground_proxy"
    return None

def static_single_values(s,right=1):
    j=right
    st=s["st"]
    cg=st["cg"]
    N=15.*m.G
    force=np.array([0.,0.,N])
    pos=np.r_[cg[:2],0.]
    ankle=np.einsum("ij,ij->i",s["axes"][j,:2],np.cross(pos-s["base"][j,:2],force))
    tau=-(st["gravity"].ravel()+s["extra"])
    arm=pos-s["E"][j]
    tau[j*4:j*4+4]-=st["dec"][j]@(st["J"][j,3].T@force+st["AA"][j].T@np.cross(arm,force))
    axis=s["goal"].copy()
    axis[j]-=ankle
    local=(pos-s["stance"][j])@s["orientation"][j]
    cop_margin=min(local[0]+.145,.025-local[0],.045-abs(local[1]))
    return tau,axis,cop_margin

def sample_metrics(s):
    if s is None:
        return {}
    st=s["st"]
    xyz=st["xyz"]
    n=st["gg"]["norm"][0]
    # Joint-to-joint closest distance is only a cross-leg spatial screening proxy.
    cross=xyz[0,:4,None]-xyz[1,None,:4]
    sep=float(np.linalg.norm(cross,axis=-1).min()*1000)
    upper=float(np.linalg.norm(st["hip"][1]-st["hip"][0])*1000)
    return dict(body_pose=s["body"].tolist(),motor_angles_deg=s["motor_deg"].tolist(),
                theta_phi_deg=s["theta_phi"],ankle_intrinsic_deg=np.rad2deg(s["angles"]).tolist(),
                ankle_closure_mm=s["closure_m"]*1000,
                stance_reference_m=s["stance"].tolist(),COM_m=st["cg"].tolist(),
                foot_lowest_mm=(1000*s["pressure_lowest_m"]).tolist(),
                W_A_floor_mm=(1000*s["wheel_gaps"]).tolist(),centers_C_D_P_E_W_A_m=xyz.tolist(),
                wheel_axes_world=n.tolist(),main_wheel_track_mm=1000*abs(float(xyz[1,4,1]-xyz[0,4,1])),
                aux_wheel_track_mm=1000*abs(float(xyz[1,5,1]-xyz[0,5,1])),
                W_DP_proxy_mm=s["stand_W_DP_mm"],other_legacy_projection_mm=s["projected_other_mm"],
                cross_leg_min_joint_center_mm=sep,ball_center_track_mm=upper)

def target_e1(b,design,sc,sole,topology,laws,neutral):
    @lru_cache(maxsize=24)
    def cached(point):
        pose=np.asarray(point,dtype=float)
        s=state(design,sc,pose,sole,STANCE,topology,laws,neutral)
        if s is None:
            return 1000.+15*np.sum((pose-b)**2)
        tau,discrep,cop=static_single_values(s)
        t=max(abs(tau))
        errors=np.r_[max(0,t-11.16)/2,
                np.maximum(0,abs(discrep.ravel())-.020)/1.0,
                max(0,-cop)/.018,
                max(0,np.rad2deg(abs(s["angles"][:,2])).max()-.05)/2,
                max(0,np.rad2deg(abs(s["angles"][:,0])).max()-30)/5,
                max(0,max(abs(s["motor_deg"]))-sc.drive_window)/3,
                max(0,np.max(abs(s["theta_deg"]-90))-sc.theta)/2,
                max(0,-np.min(s["wheel_gaps"]))/.025,
                max(0,s["closure_m"]-m.TOL)/.001]
        return float(errors@errors + .005*t)

    def objective(x):
        # SciPy passes an ndarray. Cache its exact components without rounding
        # away the finite-difference perturbations used by SLSQP.
        return cached(tuple(np.asarray(x,dtype=float)))

    return objective

def controller_path(record,design,sc,topology,b,e1,stepsize,sole,laws,neutral,budget):
    places=[]
    for i in range(57):
        feet=sole.copy(); rots=STANCE.copy()
        if i<=16:
            u=i/16
            blend=u*u*(3-2*u)
            body=(1-blend)*b+blend*e1
            contacts=("E","E")
            F=[(0,0,5.),(1,0,5.)] if i==0 else ([(0,0,0.)] if i==16 else [])
        elif i<48:
            u=(i-16)/32
            ramp=u*u*(3-2*u)
            lift=(i-16)/24 if i<=40 else (48-i)/8
            feet[0,0]+=stepsize*ramp
            feet[0,2]+=.025*np.sin(.5*np.pi*lift)**2
            body=e1.copy()
            contacts=("","E")
            F=[]
        else:
            feet[0,0]+=stepsize
            u=(i-48)/8
            body=(1-.35*u)*e1+.35*u*b
            contacts=("E","E")
            F=([(0,0,0.)] if i==48 else ([(0,0,5.)] if i==56 else []))
        places.append((body,feet,rots,contacts,F))
    return places

def aim_wheels(design,sc,topology,previous,laws,neutral,budget):
    b,p,R,*_=previous
    bounds=(*POSE_BOUNDS[:5],(.38,.70))
    start=b.copy()
    start[-1]=.58
    def objective(x):
        s=state(design,sc,x,p,R,topology,laws,neutral)
        if s is None:
            return 500.+np.sum((x-start)**2)
        gap=s["wheel_gaps"]
        stat=np.r_[gap[0,1]/.012,np.minimum(gap.ravel(),0)/.008,
            np.maximum(0,abs(s["motor_deg"])-sc.drive_window)/4.,
            np.maximum(0,abs(s["theta_deg"].ravel()-90.)-sc.theta)/3.,
            np.maximum(0,np.abs(s["angles"][:,2])-ANKLE_YAW)/.02,
            max(0,s["closure_m"]-m.TOL)/.001]
        return float(stat@stat+0.02*np.linalg.norm(x[:5]-b[:5]))
    target=budget.optimize(objective,start,bounds,iterations=90)
    s=state(design,sc,target.x,p,R,topology,laws,neutral)
    if s is None or abs(s["wheel_gaps"][0,1])>m.TOL:
        return None,dict(wheel_target_objective=float(target.fun),wheel_target_min_A_gap_mm=
                         None if s is None else 1000.*float(s["wheel_gaps"][0,1]))
    return target.x,dict(wheel_target_objective=float(target.fun))

def stance_symmetric_residual(s):
    st=s["st"]
    vertical=np.array([0.,0.,15.*m.G/2])
    points=[]
    for side in range(2):
        xy0=np.r_[s["stance"][side,:2],0.]
        axes=s["axes"][side,:2]
        map_xy=axes@np.cross(np.eye(3)[:2],vertical).T
        offset=axes@np.cross(xy0-s["base"][side,:2],vertical).T
        # Compute the moment of each axis around its own axis point.
        offset=np.array([axes[k]@np.cross(xy0-s["base"][side,k],vertical) for k in range(2)])
        correction=np.linalg.solve(map_xy,s["goal"][side]-offset)
        points.append(xy0[:2]+correction)
    return np.mean(points,axis=0)-st["cg"][:2]

def fit_level_stance(b,design,sc,sole,topology,laws,neutral,budget):
    # First locate a flat double-support body placement for this fixed
    # mechanical law; the full wrench is still checked by the pressure LP.
    def balance(x):
        body=b.copy(); body[0]=x
        st=state(design,sc,body,sole,STANCE,topology,laws,neutral)
        if st is None or clean_geometry(st,("E","E")):
            return None
        try:
            return float(stance_symmetric_residual(st)[0])
        except np.linalg.LinAlgError:
            return None
    grid=np.unique(np.r_[b[0],np.linspace(-.12,.135,11)])
    previous=None
    brackets=[]
    for x in grid:
        f=balance(x)
        if f is None:
            previous=None
            continue
        if abs(f)<1e-6:
            fitted=b.copy(); fitted[0]=x
            return fitted
        if previous is not None and f*previous[1]<0:
            brackets.append((previous[0],x))
        previous=x,f
    for bounds in sorted(brackets,key=lambda ab:abs(.5*(ab[0]+ab[1])-b[0]))[:1]:
        try:
            def residual(x):
                value=balance(x)
                if value is None:
                    raise ValueError("stance bracket left continuous geometry")
                return value
            root=budget.root(residual,bounds)
            if root.converged:
                fitted=b.copy(); fitted[0]=root.root
                return fitted
        except (ValueError,TypeError):
            pass
    return b

def solve_pressure(system,budget):
    result=budget.lp(system,method="highs-ipm")
    if result.status==4:
        # A numerical failure is not a proof of infeasibility.
        result=budget.lp(system,method="highs-ds")
    return result


def solve_frame(st,design,contacts,targets,budget,cap=m.CAP):
    trouble=clean_geometry(st,contacts)
    if trouble:
        return trouble,None,None
    system=m.contact_system(st["st"],design,contacts,st["stance"],st["orientation"],
            shape=FOOT_SHAPE,cap=cap,targets=targets,axis_data=(st["axes"],st["base"],st["goal"]),
            motor_extra=st["extra"])
    if system is None:
        return "pressure_support_geometry",None,None
    result=solve_pressure(system,budget)
    if not result.success:
        return f"force_status_{result.status}",system,dict(force_message=str(result.message))
    metrics=m.result_metrics(system,result.x)
    if metrics["force_error_N"]>1e-5 or metrics["moment_error_Nm"]>1.e-6:
        return "balance_residual",system,None
    return "pointwise_pass",system,metrics

def couple(systems,budget):
    joint=m.independent(systems)
    widths=[len(x["bounds"]) for x in systems]
    offsets=np.r_[0,np.cumsum(widths)]
    idxr,idxc,datas=[],[],[]
    rhs=[]
    for i,(a,b) in enumerate(zip(systems,systems[1:])):
        dt=T0[i+1]-T0[i]
        for u,v in zip(a["force"].reshape(18,-1),b["force"].reshape(18,-1)):
            ia=np.flatnonzero(u); ib=np.flatnonzero(v)
            if len(ia)+len(ib)==0:
                continue
            for sign in (-1.,1.):
                idxr.extend([len(rhs)]*(len(ia)+len(ib)))
                idxc.extend((offsets[i]+ia).tolist()+(offsets[i+1]+ib).tolist())
                datas.extend((sign*u[ia]).tolist()+(-sign*v[ib]).tolist())
                rhs.append(CONSENSUS_FX*dt)
    limits=sparse.csr_matrix((datas,(idxr,idxc)),shape=(len(rhs),int(offsets[-1])))
    joint["ub"]=sparse.vstack((joint["ub"],limits),format="csr")
    joint["u"]=np.r_[joint["u"],rhs]
    fit=solve_pressure(joint,budget)
    return fit,offsets

def paths(record,design,sc,which,budget,laws,neutral,*,max_steps=81):
    topology,active,theta,x,y,roll,pitch,height,distance=TRIES[which]
    sc=m.replace(sc,drive_window=active,theta=theta)
    sole=m.lat.anchors(sc)
    b=fit_level_stance(np.array([x,0.,0.,0.,0.,.80]),design,sc,sole,topology,laws,neutral,budget)
    e1start=np.array([x,y*(sc.foot_track/.4),roll,pitch,0.,height])
    header=dict(id=record["id"],attempt=which,track_m=sc.track,foot_track_m=sc.foot_track,
                topology=topology,window_deg=active,theta_half_deg=theta,
                foot_shape=FOOT_SHAPE,forward_target_mm=distance*1000)
    catalog=[]; systems=[]
    # Check the initial point before committing a local nonlinear search.
    st=state(design,sc,b,sole,STANCE,topology,laws,neutral)
    stage0,system0,answer=solve_frame(st,design,("E","E"),[(0,0,5.),(1,0,5.)],budget)
    if stage0!="pointwise_pass":
        catalog.append(dict(header,step=0,event="E0",status=stage0,**sample_metrics(st),**(answer or {})))
        return dict(header,status=stage0,first_failure=0,last_pointwise_event=None,n_pointwise=0,
                    chain_complete=False,scope="tested_initial_pose_only"),catalog
    e1=budget.optimize(target_e1(b,design,sc,sole,topology,laws,neutral),e1start,POSE_BOUNDS,iterations=55)
    candidate=state(design,sc,e1.x,sole,STANCE,topology,laws,neutral)
    holding={"candidate_body_pose":e1.x.tolist(),"optimizer_status":int(e1.status)}
    if candidate is not None:
        tau,axis_error,cop=static_single_values(candidate)
        holding.update(candidate_peak_Nm=float(max(abs(tau))),candidate_torques_Nm=tau.tolist(),
                       candidate_passive_residual_Nm=axis_error.tolist(),
                       candidate_cop_margin_mm=1000.*cop,
                       candidate_pose_screen=clean_geometry(candidate,("E","E")))
    positions=controller_path(record,design,sc,topology,b,e1.x,distance,sole,laws,neutral,budget)
    wheel_target_done=False
    last=None
    for step in range(max_steps):
        extra={}
        if step>=len(positions) and not wheel_target_done:
            pose_end,extra=aim_wheels(design,sc,topology,positions[-1],laws,neutral,budget)
            if pose_end is None:
                catalog.append(dict(header,step=step,event="E3_to_E4",status="local_first_aux_geometry_not_found",**extra))
                break
            past,p,R,*_=positions[-1]
            ts=state(design,sc,pose_end,p,R,topology,laws,neutral)
            mods=["E","E"]
            for side in range(2):
                for w,tag in enumerate("WA"):
                    if abs(ts["wheel_gaps"][side,w])<=m.TOL:
                        mods[side]+=tag
            for k in range(57,81):
                if k<72:
                    u=(k-56)/16
                    positions.append(((1-u)*past+u*pose_end,p,R,("E","E"),[]))
                else:
                    target=5.*(k-72)/8
                    positions.append((pose_end,p,R,tuple(mods),[(0,2,target)]))
            wheel_target_done=True
        body,piv,R,mode,targets=positions[step]
        if step==0:
            s=st
            status,system,result=stage0,system0,answer
        else:
            s=state(design,sc,body,piv,R,topology,laws,neutral)
            status,system,result=solve_frame(s,design,mode,targets,budget)
        ep=EVENTS.get(step)
        row=dict(header,step=step,event=ep or "between_events",status=status,time_s=float(T0[step]),contact_mode=mode,
                 **extra,**sample_metrics(s))
        if status=="pointwise_pass":
            systems.append(system)
            if ep:
                last=ep
            row.update(result)
        else:
            row.update(result or {})
            if system is not None and step in (0,16,40,48,56,72,80):
                # A pressure-compatible short over-cap result is identifiable
                # separately from a passive-axis/contact feasibility failure.
                short=m.contact_system(s["st"],design,mode,s["stance"],s["orientation"],shape=FOOT_SHAPE,cap=m.SHORT,
                    targets=targets,axis_data=(s["axes"],s["base"],s["goal"]),motor_extra=s["extra"])
                if short is not None:
                    d=solve_pressure(short,budget)
                    row["short_numeric_status"]=int(d.status)
                    if d.success:
                        r=m.result_metrics(short,d.x)
                        row["short_only_peak_Nm"]=r["peak_Nm"]
            catalog.append(row)
            break
        catalog.append(row)
    passed=len(systems)
    coupled=False
    prefix_coupled_status=None
    if passed>1:
        fit,off=couple(systems,budget)
        prefix_coupled_status=int(fit.status)
        if fit.success:
            for i,s in enumerate(systems):
                v=m.result_metrics(s,fit.x[off[i]:off[i+1]])
                catalog[i]["coupled_peak_Nm"]=v["peak_Nm"]
                catalog[i]["coupled_forces_N"]=v["forces_N"]
                catalog[i]["coupled_torques_Nm"]=v["torques_Nm"]
            coupled=True
    if passed==1:
        coupled=True
    checks={}
    if passed>=41:
        checks["flight_peak_mm"]=max(r["foot_lowest_mm"][0] for r in catalog[17:41])
    if passed>=57:
        checks["land_delta_mm"]=abs(catalog[48]["stance_reference_m"][0][0]-catalog[0]["stance_reference_m"][0][0])*1000
        checks["landing_pressure_area_mm2"]=catalog[56]["active_pressure_area_mm2"][0]
    criteria=(checks.get("flight_peak_mm",0)>=20. and checks.get("land_delta_mm",0)>=100.-1e-8 and
              checks.get("landing_pressure_area_mm2",0)>=50.-1e-6)
    full=passed==81 and coupled and criteria
    status="analytic_path_candidate" if full else catalog[-1]["status"] if passed<len(catalog) else "failed_joint_or_event"
    return dict(header,status=status,first_failure=passed if passed<len(catalog) else None,
                last_pointwise_event=last,last_coupled_event=last if coupled else None,last_pointwise_step=passed-1,
                n_pointwise=passed,coupled_prefix_lp_status=prefix_coupled_status,
                chain_complete=full,E1_search_diagnostic=holding,terminal_optimizer_iterations=int(e1.nit),
                terminal_search_merit=float(e1.fun),**checks),catalog

def json_csv_rows(rr):
    for r in rr:
        yield {k:json.dumps(v,ensure_ascii=False,separators=(",",":")) if isinstance(v,(list,tuple,dict)) else v
               for k,v in r.items()}

def read_jsonl(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig") as stream:
        return [json.loads(line) for line in stream if line.strip()]


def detailed_calls():
    rows=[]
    inputs=[]
    paths=sorted(HERE.glob("R6-2_调用_详细*.jsonl"),key=lambda p:(p.stat().st_ctime_ns,p.name))
    for path in paths:
        part=read_jsonl(path)
        assert [row["call"] for row in part]==list(range(1,len(part)+1)),path
        inputs.append(dict(file=path.name,number_of_calls=len(part),sha256=sha256(path.read_bytes()).hexdigest()))
        for row in part:
            rows.append(dict(merged_call=len(rows)+1,source_log=path.name,**row))
    return rows,inputs


def append_jsonl(path,rows):
    with path.open("a",encoding="utf-8") as stream:
        for row in rows:
            stream.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")


class Output:
    live=HERE/"R6-2_详细实时摘要.jsonl"
    live_trace=HERE/"R6-2_详细实时逐帧.jsonl"

    def __init__(self):
        self.summary=read_jsonl(self.live)
        self.trace=read_jsonl(self.live_trace)

    def record(self,result,trace):
        self.summary.append(result)
        self.trace.extend(trace)
        append_jsonl(self.live_trace,trace)
        append_jsonl(self.live,[result])

    def finalize(self,budget,light_run_count,stop):
        calls,sources=detailed_calls()
        file=HERE/"R6-2_详细调用合并_当前.jsonl"
        with file.open("w",encoding="utf-8") as stream:
            for row in calls:
                stream.write(json.dumps(row,ensure_ascii=False)+"\n")
        write_csv("R6-2_详细逐帧.csv",list(json_csv_rows(self.trace)))
        write_csv("R6-2_详细方案汇总.csv",list(json_csv_rows(self.summary)))
        full_by_config=Counter(r["config"].split("/")[0] for r in calls)
        tried_by_config=Counter(r["id"] for r in self.summary)
        dump("R6-2_详细验收.json",dict(
             attempts=len(self.summary),statuses=dict(Counter(r["status"] for r in self.summary)),
             complete=[r for r in self.summary if r.get("chain_complete")],
             declarations=dict(limit_detailed=14000,limit_total=24000,light=light_run_count,
                      detailed=len(calls),review=0,total=light_run_count+len(calls),
                      methods=dict(Counter(r["method"] for r in calls)),sources=sources,
                      per_configuration=full_by_config),
             local_new_run=budget.summary(),attempts_per_configuration=tried_by_config,
             stop=stop,finite_scope="local anchored path family with fixed neutral assembly, shared original sole, two C2 topologies"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--new-attempts",type=int,default=None,help="Optional checkpoint after this many new attempts.")
    parser.add_argument("--compact-only",action="store_true",help="Resume the paired compact configurations.")
    args=parser.parse_args()
    info=load(HERE/"R6-2_详细候选输入.json")
    prior=load(HERE/"R6-2_轻筛验收.json")["budget"]["calls"]
    assert prior==len(read_jsonl(HERE/"R6-2_调用_轻筛.jsonl"))
    spent,sources=detailed_calls()
    used=Counter(r["config"] for r in spent)
    budget=m.Budget("详细接续",14000-len(spent),prior+len(spent))
    for i in range(1,1000):
        path=HERE/f"R6-2_调用_详细接续_{i:03}.jsonl"
        if not path.exists():
            budget.path=path
            break
    else:
        raise RuntimeError("No unassigned continuation log")
    out=Output()
    laws,neutral=setup()
    selected=(*info["controls"],*info["historical"],*info["new"])
    by_id={x["id"]:x for x in selected}
    already_traced={(r["id"],r.get("pair_case"),r["attempt"]) for r in out.trace}
    for r in out.summary:
        trace_key=(r["id"],r.get("pair_case"),r["attempt"])
        if r.get("first_failure")!=0 or trace_key in already_traced:
            continue
        _,_,_,x,*_=TRIES[r["attempt"]]
        cfg=by_id[r["id"]]
        des=m.make_design(cfg)
        sc=m.scenario(cfg,r["foot_track_m"],r["window_deg"],r["theta_half_deg"])
        st=state(des,sc,[x,0.,0.,0.,0.,.8],m.lat.anchors(sc),STANCE,r["topology"],laws,neutral)
        out.trace.append(dict(r,event="E0",step=0,metadata="reconstructed_preflight_seed_no_resolve",**sample_metrics(st)))
    ordered=[*info["controls"]]
    for i in range(max(len(info["historical"]),len(info["new"]))):
        for pool in (info["historical"],info["new"]):
            if i<len(pool):
                ordered.append(pool[i])

    if args.compact_only:
        ordered=[r for r in ordered if r.get("compact")]
    print(f"Verified historical spend: light {prior}, detailed {len(spent)}, "
          f"remaining detailed {budget.maximum}; {len(ordered)} configurations",flush=True)
    fresh=0
    for which in (3,4,5,0,1,2):
        for index,rec in enumerate(ordered):
            des=m.make_design(rec)
            if des is None:
                continue
            cases=m.track_cases(rec)
            for name,feet in cases:
                existing=[o for o in out.summary if o["id"]==rec["id"] and
                          o["foot_track_m"]==feet and o.get("pair_case")==name]
                history=[o for o in out.summary if o["id"]==rec["id"]]
                if rec.get("compact"):
                    # Historic fixed E0 preflight screens did not dispatch E1.
                    # A/B share the same initial template indices. Limit the
                    # configuration to six actual E1 starts across both.
                    distinct_templates={o["attempt"] for o in history}
                    optimizer_keys={r["config"] for r in spent
                                    if r["config"].split("/")[0]==rec["id"] and r["method"]=="SLSQP"}
                    optimizer_keys.update(o for o in budget.per_candidate
                                          if o.split("/")[0]==rec["id"] and
                                          any(t["attempt"]==int(o.rsplit("/",1)[1]) and
                                              t.get("pair_case")==o.split("/")[1] and "E1_search_diagnostic" in t
                                              for t in history))
                    cap_reached=len(optimizer_keys)>=6 or (which not in distinct_templates and len(distinct_templates)>=6)
                else:
                    cap_reached=len(history)>=6
                if (cap_reached or any(o.get("chain_complete") for o in existing) or
                    any(o["attempt"]==which and o.get("status")!="solver_error" for o in existing)):
                    continue
                if budget.count>=budget.maximum:
                    out.finalize(budget,prior,"detailed_budget_exhausted")
                    return
                label=f"{rec['id']}/{name}/{which}"
                all_calls=sum(used[f"{rec['id']}/{case}/{n}"]+
                              budget.per_candidate[f"{rec['id']}/{case}/{n}"]
                              for case,_ in cases for n in range(len(TRIES)))
                # Keep all historical preflights and this first continued seed
                # within the first-sweep quota, including the interrupted dispatch.
                if which==3:
                    shared_left=max(0,256-all_calls)
                    case_left=(128-used[label]-budget.per_candidate[label]) if len(cases)==2 else shared_left
                    allowance=min(shared_left,case_left)
                else:
                    allowance=128 if len(cases)==2 else 180
                if allowance<=0:
                    continue
                budget.select(label,allowance)
                sc=m.scenario(rec,feet)
                try:
                    result,trace=paths(rec,des,sc,which,budget,laws,neutral)
                except m.BudgetLimit:
                    result=dict(id=rec["id"],track_m=sc.track,foot_track_m=feet,attempt=which,
                                status="budget_interrupted",chain_complete=False)
                    trace=[]
                except (RuntimeError, ValueError, TypeError, FloatingPointError, np.linalg.LinAlgError) as err:
                    result=dict(id=rec["id"],track_m=sc.track,foot_track_m=feet,attempt=which,
                                status="solver_error",error=str(err),chain_complete=False)
                    trace=[]
                result.update(pair_case=name,role=rec["stratum"],call_count=budget.count-budget.start_count)
                for row in trace:
                    row["pair_case"]=name
                out.record(result,trace)
                fresh+=1
                if args.new_attempts is not None and fresh>=args.new_attempts:
                    out.finalize(budget,prior,"explicit_checkpoint")
                    return
            if index%4==0 or index==len(ordered)-1:
                print(f"R6-2 detailed seed {which+1}, configuration {index+1}/{len(ordered)}, "
                      f"{len(spent)+budget.count} solver calls, {len(out.summary)} attempts",flush=True)
    out.finalize(budget,prior,"approved_local_seeds_exhausted")


if __name__=="__main__":
    main()
