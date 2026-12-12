"""Exact pressure LP with added-part wrenches and passive/active axle laws."""
from real_model import *


def add_rows(model,ub=None,rhs=None):
    if ub is None or len(ub)==0:
        return model
    return dict(model,ub=sparse.vstack([model["ub"],np.asarray(ub)],format="csr"),u=np.r_[model["u"],rhs])


def build(st,bundle,side,zero,lift,spec=None,layer="ideal",mass_opts=None,rated_scale=1.,foot_mode=True):
    r=u.support(side)
    if spec is None:
        assert layer=="ideal"
        return (*u.system(st,bundle,side,zero,lift),None,None,st)
    st1,hw=local_state(st,spec,mass_opts)
    mat,ids=u.system(st1,bundle,side,zero,lift)
    if mat is None:
        return None,ids,hw,None,st1
    rows=mat["u"].copy()
    p=mat["point_count"]*8
    qg=mat["q"]+hw["extra_ankle_gravity_projection_Nm"].ravel()
    grav=mat["gravity"]+hw["extra_power_Jacobian_Nm"]
    rows[p:p+16]=np.r_[-grav,grav]
    rows[-4:]=np.r_[16.-qg[[1,4]],16.+qg[[1,4]]]
    bb=mat["b"].copy()
    bb[2]=9.81*hw["total_kg"]
    mat.update(u=rows,b=bb,gravity=grav,q=qg)
    if layer=="mass":
        return mat,ids,hw,None,st1
    h=law(st,spec)
    ub=[];rhs=[]
    for leg in (0,1):
        for i,is_active in enumerate(spec["actives"]):
            j=3*leg+i
            Z=-mat["qF"][j]
            g=-qg[j]
            if is_active:
                cap=spec["drive"][i]["cap_Nm"][1]*rated_scale
                lb,hi=-cap,cap
            else:
                v=h["provided_passive_Nm"][leg,i]
                lb,hi=v-ROLL_BAND,v+ROLL_BAND
            ub.extend([Z,-Z]);rhs.extend([hi-g,-lb+g])
    mat=add_rows(mat,ub,rhs)
    if all(spec["actives"]):
        nd=32
        radii=rated_scale*np.asarray([cfg["cap_Nm"][1] for cfg in spec["drive"]])
        angles=(np.arange(nd)+.5)*2.*np.pi/nd
        W=np.c_[np.cos(angles),np.sin(angles)]/radii
        for leg in (0,1):
            js=np.arange(2)+leg*3
            mat=add_rows(mat,-W@mat["qF"][js],np.cos(np.pi/nd)+W@qg[js])
    return mat,ids,hw,h,st1


def independent_added_power(st,hw,h,spec):
    weights=np.array([x["used_kg_per_side"] for x in hw["parts"]])
    xyz0=np.stack([x["world_CG_m"] for x in hw["parts"]],axis=1)
    v=st["st"]; q=v["q"]; body=v["gg"]["world_R"][0]
    C=n.chart_of(st)["rot"]
    rr=xyz0-st["E"][:,None]
    des=st["design"]
    eps=1.e-6
    def energy(angles):
        local,norm,reg=D.m.leg_geometry(des,angles)
        assert reg.all()
        xyz=local@body.T+v["hip"][:,None]
        cx=(xyz[:,3]-xyz[:,0])/des.lengths[2]
        cy=-norm@body.T
        basis=np.stack([cx,cy,np.cross(cx,cy)],axis=-1)@C.transpose(0,2,1)
        rotated=xyz[:,3,None]+np.einsum("lij,laj->lai",basis,rr)
        return 9.81*np.einsum("a,la->",weights,rotated[:,:,2])
    tau=[]
    for ll in (0,1):
        for k in range(4):
            j=np.zeros((2,4))
            j[ll]=v["dec"][ll].T[:,k]*eps
            delta=j.reshape(2,2,2)
            tau.append((energy(q-delta)-energy(q+delta))/(2*eps))
    local=np.zeros((2,3))
    for j in (0,1):
        for ax in range(3):
            pivot=st["base"][j,ax]
            ids=[i for i,x in enumerate(hw["parts"]) if x["mass_host_index"]<=min(ax,1)]
            z=xyz0[j,ids]-pivot
            pa=Rotation.from_rotvec(-eps*st["axes"][j,ax]).apply(z)+pivot
            pb=Rotation.from_rotvec(eps*st["axes"][j,ax]).apply(z)+pivot
            local[j,ax]=9.81*(weights[ids]@(pa[:,2]-pb[:,2]))/(2*eps)
    local_error=abs(local-hw["extra_ankle_gravity_projection_Nm"]).max()
    delta=None
    if h is not None:
        delta=np.zeros((2,2))
        for j in (0,1):
            for ax in (0,1):
                a=st["angles"].copy()
                a[j,ax]+=eps
                b=st["angles"].copy()
                b[j,ax]-=eps
                up=law(dict(st,angles=a),spec)["potential_J"][j,ax]
                dn=law(dict(st,angles=b),spec)["potential_J"][j,ax]
                delta[j,ax]=(up-dn)/(2*eps)-h["provided_passive_Nm"][j,ax]
    return dict(added_motor_gravity_fd_Nm=tau,added_ankle_gravity_fd_Nm=local,
                motor_error_Nm=float(np.max(abs(np.asarray(tau)-hw["extra_power_Jacobian_Nm"]))),
                ankle_axis_error_Nm=float(local_error),passive_potential_delta_Nm=delta)


def metrics(st,mat,ids,x,hw,h,spec,side,zero,*,rated_scale=1.,review=True):
    # Calculate no-hardware virtual work and then add physical extra terms once.
    p=mat["point_count"]*8
    old=mat
    g=np.zeros((2,3)) if hw is None else hw["extra_ankle_gravity_projection_Nm"]
    if hw is not None:
        old=dict(mat,gravity=mat["gravity"]-hw["extra_power_Jacobian_Nm"])
    prev=s.detailed(st,old,x,certificate=review)
    old_error=0.
    if review:
        old_error=c.compare_power(st,prev)["combined_peak_error_Nm"]
        prev.pop("pressure_and_traction_certificate",None)
    raw=np.asarray(prev["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])-g
    net=-(mat["motor"]@x+mat["gravity"])
    mg=s.margins(prev,dict(state=st),CAP)
    z=np.zeros((NGRID,3))
    z[ids]=x[:-1].reshape((-1,3))
    low=np.asarray(prev["foot_load_N"])
    legmax=max(abs(net))
    mg.update(active49_deg=49.-abs(st["motor_deg"]).max(),pressure_kPa=VOLUME-max(prev["peak_pressure_kPa"]),
        continuous_motor_Nm=CAP-legmax,active_optimization_cap_Nm=CAP-legmax,
        foot_Pitch_Nm=PITCH-max(abs(raw[:,1])))
    adjusted_axis=-mat["q"].reshape(2,3)-(mat["qF"]@x).reshape(2,3)
    add_check=None if hw is None or not review else independent_added_power(st,hw,h,spec)
    errors=dict(lp_inequality=float(max(0.,(mat["ub"]@x-mat["u"]).max())),
         equality=float(max(abs(mat["eq"]@x-mat["b"]))),
         bound=float(max(max(0.,(a-z0) if a is not None else 0.,(z0-b) if b is not None else 0.)
            for (a,b),z0 in zip(mat["bounds"],x))),
         old_virtual_work_Nm=old_error,added_virtual_work=add_check,axis_crosscheck_Nm=float(abs(raw-adjusted_axis).max()))
    k=u.support(side)
    valid=(errors["lp_inequality"]<=1.e-7 and errors["bound"]<=1.e-7 and errors["axis_crosscheck_Nm"]<1.e-6
        and old_error<=1.e-6 and (add_check is None or max(add_check["motor_error_Nm"],add_check["ankle_axis_error_Nm"],
             0. if h is None else abs(add_check["passive_potential_delta_Nm"]).max())<=1.e-6)
        and prev["force_error_N"]<=1.e-5 and prev["moment_error_Nm"]<=1.e-6
        and mg["continuous_motor_Nm"]>=-1.e-7 and mg["foot_Pitch_Nm"]>=-1.e-7
        and mg["pressure_kPa"]>=-1.e-6 and mg["friction"]>=-1.e-7)
    if zero:
        valid &= (abs(low[1-k]).max()<=1.e-5 and abs(z[(1-k)*CELLS:(2-k)*CELLS]).max()<=1.e-5
                  and abs(low[k,2]-mat["b"][2])<=1.e-5)
    drives=np.zeros((2,2))
    passive=np.zeros((2,2))
    residual=None
    combined=None
    local_load=-np.asarray(prev["CPE_on_foot_force_N"])
    axis_dist=None
    if hw is not None:
        local_load+=hw["extra_at_E_force_N"]
        axis_dist=low[:,None,:]+np.stack([np.zeros_like(hw["local_axis_distal_added_mass_kg"]),
                np.zeros_like(hw["local_axis_distal_added_mass_kg"]),
                -9.81*(.18+hw["local_axis_distal_added_mass_kg"])],axis=-1)
    if h is not None:
        drives=np.where(h["actives"],raw[:,:2],0.)
        passive=h["provided_passive_Nm"]
        residual=raw[:,:2]-passive-drives
        mg["passive_balance_Nm"]=ROLL_BAND-abs(residual).max()
        mg["ankle_travel_deg"]=h["foot_mode_travel_deg"].min()
        active_bounds=np.array([d["cap_Nm"][1] if d else np.inf for d in spec["drive"]])*rated_scale
        active_min=np.min(active_bounds-abs(drives))
        mg["active_output_Nm"]=None if np.isinf(active_min) else active_min
        pc=np.where(h["actives"],0.,np.abs(passive))
        mg["elastic_element_Nm"]=np.min(np.asarray(spec["passive_capacity_Nm"])-pc)
        mg["cam_motion_m"]=h.get("cam_margin")
        valid &= mg["passive_balance_Nm"]>=-1.e-7 and mg["ankle_travel_deg"]>=-1.e-7 and mg["elastic_element_Nm"]>=-1.e-7
        if mg["cam_motion_m"] is not None:
            valid &= mg["cam_motion_m"]>=-1.e-7
        if all(spec["actives"]):
            scaled=drives/active_bounds
            combined=np.linalg.norm(scaled,axis=1)
            mg["combined_capacity_fraction"]=1.-max(combined)
            valid &= mg["combined_capacity_fraction"]>=-1.e-7
    if hw is not None:
        valid &= hw["achieved_15kg"]
    drive_motor=None
    if h is not None:
        drive_motor=[[None if d is None else drives[j,i]/(d["reduction"]*d["static_assumed_efficiency"])
                    for i,d in enumerate(spec["drive"])] for j in (0,1)]
    return dict(prev,foot_load_N=low,accepted=bool(valid),issue=None if valid else "full_residual_or_component_limit",
        margins=mg,net_legs_Nm=net,peak_Nm=legmax,
        ideal_on_foot_axis_Roll_Pitch_Yaw_Nm=raw,ground_grid_N=z,
        cell_pressure_kPa=z[:,2]*40.,grid_active_ids=ids,
        motor_base_reference_Nm=prev["torques_Nm"],ankle_active_output_Nm=drives,
        motor_side_static_Nm=drive_motor,ankle_passive_output_Nm=passive,signed_balance_residual_Nm=residual,
        local_axis_action_on_CPE_Nm=-raw,installed_total_force_about_E_N=local_load,
        installed_total_moment_about_E_Nm=np.asarray(prev["foot_on_CPE_moment_at_E_Nm"])+(0. if hw is None else hw["extra_at_E_couple_Nm"]),
        axis_distal_force_with_foot_gravity_N=axis_dist,active_combination_utilization=combined,
        stiffness_and_travel=h,hw=hw,errors=errors, state=n.frame_data(st),
        sole_orientation_world=st["orientation"],leg_twist_rad=st["st"]["gg"]["pose"][0,5:],
        transmission_sine=s.phase_margin(st)[0],upper_sigma_min=s.phase_margin(st)[1],CPE_local_axes=n.chart_of(st)["rot"])


def evaluate(log,cfg,bundle,frame,spec=None,layer="ideal", *, reference=None,method="highs-ipm",
            label="",mass_opts=None,rated_scale=1.,original_pose=None,validate_given=None):
    side=frame["side"]; z=frame["lift_m"]; zero=frame["zero"]
    pose=frame["pose"] if original_pose is None else original_pose
    st=u.state(cfg,bundle,side,pose,z)
    issue=u.geom(st,side,z)
    tag={k:frame[k] for k in ("side","node","stage","s","path_id","lift_m","zero") if k in frame}
    tag.update(pose=pose,layer=layer,candidate=spec["id"] if spec else "ideal",accepted=False,
               issue=issue,source=label)
    if issue:
        if st is not None:
            tag["geometry_margins"]=s.geometry_margin(st)
        return tag
    mat,ids,hw,h,s0=build(st,bundle,side,zero,z,spec,layer,mass_opts,rated_scale)
    if mat is None:
        return dict(tag,issue="pressure_model")
    if validate_given is None:
        obj=mat
        if reference is not None:
            obj=u.proximity(mat,ids,reference)
        output=log.lp(label,obj,method=method)
        if not output.success:
            diag=None
            if zero and hw is not None:
                mot,ank,force=unique_wrench(s0,hw,u.support(side))
                diag=dict(motors_Nm=mot,ankle_Nm=ank,force_N=force,leg_gap_Nm=max(abs(mot))-CAP,
                         net_pitch_gap_Nm=max(abs(ank[:,1]))-PITCH)
                if h is not None:
                    p=h["provided_passive_Nm"]
                    ps=np.where(h["actives"],0.,ank[:,:2]-p)
                    ab=np.array([d["cap_Nm"][1]*rated_scale if d else np.inf for d in spec["drive"]])
                    margin=(ab-abs(ank[:,:2]))
                    combined=np.linalg.norm(ank[:,:2]/ab,axis=1)
                    diag.update(signed_passive_gap_Nm=ps,passive_excess_Nm=max(abs(ps).ravel())-ROLL_BAND,
                                active_individual_gap_Nm=np.where(np.isinf(margin),None,-margin),
                                combination_excess=float(max(combined)-1.) if all(spec["actives"]) else None,
                                foot_mode_travel_deg=h["foot_mode_travel_deg"])
            return dict(tag,issue=f"LP_{output.status}",solver_message=output.message,
                        mass_remaining_kg=None if hw is None else hw["remaining_after_kg"],analytic_single_support=diag,
                        state=n.frame_data(s0))
        ans=output.x[:len(mat["obj"])]
    else:
        grid=np.asarray(validate_given)
        ans=np.r_[grid[ids].ravel(),CAP]
    tag.update(metrics(s0,mat,ids,ans,hw,h,spec,side,zero,rated_scale=rated_scale))
    return tag


def comparator(previous,current):
    re=lambda r:np.asarray(r["foot_load_N"])
    dt=lambda r:np.asarray(r["net_legs_Nm"])
    aw=lambda r:np.asarray(r["state"]["motor_angles_deg"])
    ankle=lambda r:np.asarray(r["state"]["angles_deg"])
    gr=lambda r:np.asarray(r["ground_grid_N"])
    forces=re(current)-re(previous)
    return dict(world_forces_delta_N=forces,peak_foot_delta_N=abs(forces).max(),
        net_motor_delta_Nm=dt(current)-dt(previous),motor_angle_delta_deg=(aw(current)-aw(previous)+180.)%360.-180.,
        ankle_angle_delta_deg=ankle(current)-ankle(previous),
        max_cell_force_delta_N=abs(gr(current)-gr(previous)).max(),
        max_cell_normal_delta_N=abs(gr(current)[:,2]-gr(previous)[:,2]).max())


def short(f):
    return {k:v for k,v in f.items() if k not in ("ground_grid_N","cell_pressure_kPa","grid_active_ids")}

