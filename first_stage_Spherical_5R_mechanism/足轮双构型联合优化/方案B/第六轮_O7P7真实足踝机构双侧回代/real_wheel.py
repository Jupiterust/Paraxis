"""Wheel snapshots, margin sensitivities, and numerical failure attribution."""
from real_path import *
from real_replay import sample_frames

CW=u.t.cw
WHEEL_FILE=TAIL/"450毫米端点及收纳.jsonl"


def sdf(v,axis,r,half):
    end=float(v@axis)
    radial=np.linalg.norm(v-end*axis)-r
    z=np.array([radial,abs(end)-half])
    return np.linalg.norm(np.maximum(z,0.))+min(np.max(z),0.)


def package_proxy(st,hw,des):
    centers=st["st"]["xyz"][:,[4,5]]
    direction=st["st"]["gg"]["norm"][0]
    pairs=[]
    for part in hw["parts"]:
        r=part["sphere_proxy_mm"]
        for leg,point in enumerate(part["world_CG_m"]):
            for other in (0,1):
                for k,(rad,wide) in enumerate(((des.radius,.014),(des.aux_radius,.020))):
                    L=sdf(point-centers[other,k],direction[other],rad,wide)*1000.-r
                    pairs.append(dict(part=part["part"],owner=("L","R")[leg],wheel=("L","R")[other]+("W","A")[k],
                                  proxy_clearance_mm=L,host=part["host"],sphere_center_m=point,radius_mm=r,
                                  ground_clearance_mm=point[2]*1000.-r))
    return dict(all_pairs=pairs,worst_pair=min(pairs,key=lambda x:x["proxy_clearance_mm"]),
                worst_floor=min(pairs,key=lambda x:x["ground_clearance_mm"]),
                meaning="assumed individual spherical envelope and finite full cylinders; A includes central void in conservative proxy")


def wheel_fit(lp,st,des,reference,spec,label,law0):
    s1,hw=local_state(st,spec)
    qg=n.gravity_axis(s1,.18)+hw["extra_ankle_gravity_projection_Nm"]
    p=n.build(s1,des,("WA","WA"),law0,reference="local_CPE",mass=15.,method="body_only",cap=CAP,
            targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
    g=p["gravity"]+hw["extra_power_Jacobian_Nm"]
    nd=p["point_count"]*8
    rhs=p["u"].copy()
    rhs[nd:nd+16]=np.r_[-g,g]
    p.update(gravity=g,u=rhs)
    result=lp.lp(label,p)
    z=law(s1,spec)
    active=np.where(z["actives"],-qg[:,:2],0.)
    passive_residual=np.where(z["actives"],0.,-qg[:,:2]-z["provided_passive_Nm"])
    limit=np.array([d["cap_Nm"][1] if d else np.inf for d in spec["drive"]])
    actuator=bool(np.all(abs(active)<=limit+1.e-8))
    norm=np.linalg.norm(active/limit,axis=1)
    combined=bool(not all(spec["actives"]) or max(norm)<=np.cos(np.pi/32)+1.e-8)
    physical=np.where(z["actives"],0.,z["provided_passive_Nm"])
    stow=dict(pitch_roll_yaw_required_Nm=-qg,active_axis_Nm=active,passive_axis_Nm=physical,
         passive_residual_Nm=passive_residual,range_deg=z["foot_mode_travel_deg"],
         locked_yaw_reaction_on_upstream_Nm=qg[:,2],max_combined_norm=max(norm),
         terminal_engaged_allowed=bool(actuator and combined and abs(passive_residual).max()<=ROLL_BAND
              and np.min(z["foot_mode_travel_deg"])>=-1.e-7
              and np.max(abs(physical)-np.asarray(spec["passive_capacity_Nm"]))<=1.e-7
              and (z.get("cam_margin",.05)>=-1.e-7)),
         needed_additional_stop_or_latch_Nm=-qg[:,:2]-physical-active,
         latch_geometry_and_release_condition="unconfirmed",mode_enabled="pinned engaged per foot hypothesis")
    force=None
    accepted=False
    if result.success:
        mm=D.result_metrics(p,result.x)
        f=np.asarray(mm["forces_N"])
        w=np.zeros(2)
        for j,(side,role,band,point,_) in enumerate(p["points"]):
            if role==1:
                w[side]+=s1["st"]["gg"]["norm"][0][side]@np.cross(point-s1["st"]["xyz"][side,4],result.x[3*j:3*j+3])
        accepted=(mm["peak_Nm"]<=CAP+1.e-7 and min(f[:,2,2])>=10.-1.e-7
                  and max(abs(w))<=4.+1.e-7 and mm["force_error_N"]<=1.e-5 and mm["moment_error_Nm"]<=1.e-6)
        force=dict(**mm,wheel_torque_Nm=w)
    pkg=package_proxy(s1,hw,des)
    angles=np.rad2deg(s1["angles"])
    plate=CW.geometric_proxy(s1,des)
    return dict(wheel_mass_fit_success=accepted,wheel_leg_data=force,solver_status=int(result.status),
        missing_reference=result.message if not result.success else None,
        body_H_mm=450.,grade=reference["grade"],pose=reference["tested_deg"],
        stance_relative_pitch_change_deg=reference["delta_from_level_deg"],intrinsic_angles_deg=angles,
        absolute_active_max_deg=float(abs(s1["motor_deg"]).max()),plate_ground_gap_mm=plate["sole_mm"],
        plate_WA_proxy_mm=plate["sole_wheel_each"],plate_WA_proxy_lower_mm=plate["sole_wheel_lower_each"],
        hardware_proxy=pkg, ankle_engaged=stow,remaining_budget_kg=hw["remaining_after_kg"],CoM_m=hw["CoM_world_m"],
        actual_stow_validation="pending; dimensions, rates, supports, latch and sweep are unverified",
        allowed_proxy_full=bool(accepted and stow["terminal_engaged_allowed"] and pkg["worst_pair"]["proxy_clearance_mm"]>=0.
                 and pkg["worst_floor"]["ground_clearance_mm"]>=0. and all(np.asarray(plate["sole_mm"])>=reference["grade"])
                 and min(np.ravel(plate["sole_wheel_lower_each"]))>=0.))


def wheel():
    cfg,bundle=u.setup()
    des,sc,feet,law0,nt=bundle
    root=CW.flat_geometry_roots(des,sc,law0,nt)
    rr={p["root"]:p["s"] for p in root}
    whole=n.readl(WHEEL_FILE)
    record=[x for x in whole if x["id"]=="O7P7"]
    lg=Ledger("review","450毫米定姿及收纳")
    out=[]
    for spec in specs():
        for r in record:
            st=CW.reconstruct_state(rr[r["root"]],des,r["tested_deg"])
            sol=wheel_fit(lg,st,des,r,spec,f"{spec['id']}/stow/{r['grade']}",law0)
            out.append(dict(candidate=spec["id"],**sol))
        print("wheel",spec["id"],[x["wheel_mass_fit_success"] for x in out if x["candidate"]==spec["id"]],flush=True)
    dump("450毫米候选收纳质量与包络定姿.json",dict(cases=out,O7P6_historical=[x for x in whole if x["id"]=="O7P6"]))


def fail_projection(log,st,bundle,side,zero,lift,spec,tag):
    mat,ids,hw,_,st1=build(st,bundle,side,zero,lift,spec,"mass")
    h=law(st1,spec)
    out=dict(for_established_pose=True,ankle=h, added_mass=hw["net_both_kg"],
             cam_pressure_gate=h.get("cam_margin"),element_excess_Nm=np.maximum(
             abs(h["provided_passive_Nm"])-np.asarray(spec["passive_capacity_Nm"]),0.))
    opts=[]
    indexes=[i for i in (0,1,3,4) if not spec["actives"][i%3]]
    for i in indexes:
        q0=-mat["q"][i];q=-mat["qF"][i]
        v=[]
        for sig in (1.,-1.):
            lp=log.lp(f"{tag}/passive_{i}/{sig:+}",dict(mat,obj=sig*q))
            v.append(float(q0+q@lp.x) if lp.success else None)
        opts.append(dict(axis=i,available_under_mass_model_Nm=v,passive_fixed_Nm=h["provided_passive_Nm"].ravel()[2*(i//3)+i%3]))
    out["projection"]=opts
    return out


def sensitivity(st,bundle,side,spec):
    k=u.support(side)
    points=[]
    xp=(("mass_90pct",dict(scale=.9)),("mass_100pct",dict(scale=1.)),
        ("mass_110pct",dict(scale=1.1)),("local_x_minus_8mm",dict(position_shift_mm=[-8.,0.,0.])),
        ("local_x_plus_8mm",dict(position_shift_mm=[8.,0.,0.])))
    for name,opt in xp:
        q,hw=local_state(st,spec,opt)
        tau,ank,F=unique_wrench(q,hw,k)
        caps=[d for d in spec["drive"] if d]
        motor_side=[[a/(d["reduction"]*eta) for eta in d["static_efficiency_sensitivity"]]
               for d,a in zip(caps,ank[k,:2][np.asarray(spec["actives"])])]
        points.append(dict(name=name,condition=opt,net_mount_kg=hw["net_both_kg"],CoM_m=hw["CoM_world_m"],
                exact_rigid_resultant_leg_Nm=tau,exact_rigid_resultant_ankle_Nm=ank,support_force_N=F,
                excess_leg_Nm=max(abs(tau))-CAP,active_inputs_sensitivity_Nm=motor_side))
    q0,hw0=local_state(st,spec,dict(scale=0.))
    tau0,*_=unique_wrench(q0,hw0,k)
    q1,hw1=local_state(st,spec)
    tau1,*_=unique_wrench(q1,hw1,k)
    delta=tau1-tau0
    maximum=[]
    for a,b in zip(tau0,delta):
        if abs(b)>1.e-9:
            maximum.append((CAP-np.sign(b)*a)/abs(b))
    return dict(pose_type="fixed one-foot zero contact; necessity not joint feasibility", tests=points,
             largest_positive_frozen_spatial_mass_scale_from_leg_only=max(0.,min(maximum)),
             neutral_fixed_pose_leg_Nm=tau0,
             assumed_ratio_efficiency_note="requirements only; rating not measured")


def diag():
    fixed=read("III_归档路径双侧判定及最长前缀.json")
    routes=final_paths()
    cfg,bundle=u.setup()
    label="机械残差及质量灵敏度"
    if (HERE/f"调用_review_{label}.jsonl").is_file():
        label += "_续跑"
    lp=Ledger("review",label)
    rows0=[]
    for spec in specs():
        key=spec["id"]
        for side,z in routes.items():
            k=fixed[key][side]["first_failed_node"]
            old=z["B"]
            if k is None or k>=len(old):
                continue
            frame=old[k]
            st=u.state(cfg,bundle,side,frame["pose"],frame["lift_m"])
            if k<16 and key in ("P1","P2","AP1","AP2-CAM"):
                proj=fail_projection(lp,st,bundle,side,False,0.,spec,f"{key}/{side}/{k}")
                rows0.append(dict(candidate=key,side=side,stage="first_fixed_failure",node=k,pose=frame["pose"],**proj))
        for side,z in routes.items():
            e=z["B"][16]
            st=u.state(cfg,bundle,side,e["pose"])
            rows0.append(dict(candidate=key,side=side,stage="archived_E1_sensitivity",node=16,pose=e["pose"],
                       sensitivity=sensitivity(st,bundle,side,spec)))
    dump("首失效轴残差与质量效率敏感性.json",rows0)


if __name__=="__main__":
    with n.free_roll_model():
        if not (HERE/"450毫米候选收纳质量与包络定姿.json").is_file():
            wheel()
        if not (HERE/"首失效轴残差与质量效率敏感性.json").is_file():
            diag()

