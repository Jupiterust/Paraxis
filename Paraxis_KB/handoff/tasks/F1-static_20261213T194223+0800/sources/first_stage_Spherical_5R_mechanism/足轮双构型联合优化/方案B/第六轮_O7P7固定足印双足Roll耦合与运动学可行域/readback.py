"""Execute signed packages A, B and C on indexed archive points only."""
from collections import Counter
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
import scipy

sys.dont_write_bytecode = True
from roll_geometry import (AXES, BODY_MIRROR, BRANCH, BASE, H, OUT, SIG, TU, W, WINDOW,
                           Rotation, closed_roll, geometry, legacy, modules, rotation)

STEM = "Paraxis_O7P7固定足印下双足Roll角幅耦合与运动学可行域"
TASKS = BASE/"第六轮_任务书待联合审核"
TASK = TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
PROPOSAL = TASKS/(STEM+"_正式研究提案_v1.0_待联合审核.md")
SEAL = "8b928e6e6d595813d1752d229e708cc20f737b77815e11160106642ccf691f8c"
PROPOSAL_HASH = "16e2855d7d784aa156d19b38143724897f631ce17c80890d5790e72cdf0163de"
SOURCE = TU/"G2_初筛姿态.jsonl"
TRACK = .250
STEP_MM = 1e-3
ROLL_TOL = 1e-7
NAMES = ("X","Y","Z","wx","wy","wz")
WIT = BASE/"第六轮_O7P7水平A板_左右064镜像差异归因与共用Roll弹性复核"
SOURCE_E = WIT/"E_两派生组原始接触与摩擦独立核验.csv"
SOURCE_J = BASE/"第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_csv(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))

def tab(name, rows):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        for r in rows:
            writer.writerow({k:json.dumps(v,ensure_ascii=False,default=legacy.clean)
                             if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in r.items()})

def j(name, value):
    (OUT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2,default=legacy.clean,allow_nan=False)+"\n",
                          encoding="utf-8")

def seal(old):
    assert TASK.stat().st_size==9412 and sha(TASK)==SEAL
    assert PROPOSAL.stat().st_size==8950 and sha(PROPOSAL)==PROPOSAL_HASH
    prior = legacy.j(TU/"专项总账与输入复核.json")
    assert prior["global_after"] == 11939 and prior["vehicle_promotions"] == 0
    files = {TASK,PROPOSAL,TU/"专项交付_SHA256.json",TU/"三方联合结项归档记录.md",SOURCE_E,
             WIT/"B_镜像三帧精确见证逐侧.csv",SOURCE_J/"strict_model.py",SOURCE_J/"冻结参数与实际材料映射.json"}
    for name,digest in legacy.j(TU/"专项交付_SHA256.json").items():
        p=TU/name
        assert sha(p)==digest
        files.add(p)
    for p0,digest in prior["initial_and_final_sha256"].items():
        p=Path(p0)
        assert sha(p)==digest
        files.add(p)
    for p0,digest in legacy.j(WIT/"专项交付_SHA256.json").items():
        if p0 in (SOURCE_E.name,"B_镜像三帧精确见证逐侧.csv"):
            assert sha(WIT/p0)==digest
    for m in (old.u,old.u.c,old.u.s,old.hp,old.hp.rm,old.hp.rm.s,old.u.s.n.d,old.u.s.n.d.m,
              old.u.s.n.d.m.geo,old.u.s.n.d.m.geo.lat,old.u.s.n.d.m.ankle,
              old.u.s.n.d.m.ankle.geom.support.s.m):
        files.add(Path(m.__file__))
    return {str(path):sha(path) for path in sorted(files)}

def load_archive():
    raw=[]
    locations={}
    for line,s in enumerate(SOURCE.read_text(encoding="utf-8").splitlines(),1):
        r=json.loads(s)
        r["body"]=np.asarray(r["body"])
        r["delta_world_rotvec_and_xyz"]=np.asarray(r["delta_world_rotvec_and_xyz"])
        r["source_line"]=line
        posekey=legacy.key(r["body"],r["physical_support"])
        kk=str(posekey)
        key=(r["group"],posekey)
        duplicate=key in locations
        assert bool(r["repeated_local"])==duplicate
        if not duplicate:
            locations[key]=line
        r.update(pose_key=kk,canonical_line=locations[key],branch=BRANCH,
                 row_id=f"{r['group']}-{r['physical_support']}-{line:03d}")
        raw.append(r)
    assert len(raw)==264 and len(locations)==256
    unique=[a for a in raw if a["source_line"]==a["canonical_line"]]
    assert Counter(a["group"] for a in unique)=={"L":128,"R":128}
    coverage = {}
    for g in "LR":
        src = [r for r in unique if r["group"]==g and r["group"]==r["physical_support"]]
        dst = {legacy.key(r["body"],r["physical_support"]):r for r in unique if r["group"]==g and g!=r["physical_support"]}
        for r in src:
            reflected = r["body"]*BODY_MIRROR
            m = dst[legacy.key(reflected,"R" if g=="L" else "L")]
            assert np.array_equal(reflected,m["body"])
            coverage[r["row_id"]]=m["row_id"]
            coverage[m["row_id"]]=r["row_id"]
    assert len(coverage)==256
    tab("B_原始行去重及镜像索引.csv",
        [dict(row_id=r["row_id"],source_line=r["source_line"],group=r["group"],physical_support=r["physical_support"],
              original_stop=r["stop"],pose_key=r["pose_key"],branch=BRANCH,canonical_line=r["canonical_line"],
              mirror_of_canonical=coverage[f"{r['group']}-{r['physical_support']}-{r['canonical_line']:03d}"],
              original_sample_type=r["type"],body=r["body"],delta=r["delta_world_rotvec_and_xyz"])
         for r in raw])
    for r in unique:
        r["strict_mirror_id"]=coverage[r["row_id"]]
    return unique

def D_value(q, support):
    return abs(q[support])-abs(q[1-support])

def J_D(roll,support):
    if min(abs(roll["q"]))<=1e-12:
        return None
    v=np.sign(roll["q"])[:,None]*roll["Jq"]
    return v[support]-v[1-support]

def derivative_rows(id, support, body, rr):
    d=J_D(rr,support)
    jphys=np.vstack([rr["Jr"],rr["Jq"],d if d is not None else np.zeros(6)])
    units=np.r_[np.full(3,np.rad2deg(.001)),np.ones(3)]
    sv=np.linalg.svd(rr["Jq"]*WINDOW,compute_uv=False)
    singular=np.diag(rr["rho"]/.736)
    cond=np.linalg.cond(singular)
    metrics=dict(name=id,physical_support="LR"[support],body=body,r_rad=rr["r"],q_rad=rr["q"],
                 D_rad=D_value(rr["q"],support),D_deg=np.rad2deg(D_value(rr["q"],support)),
                 hip_m=rr["hip"],foot_to_hip_longitudinal_plane_a_b_m=np.c_[rr["a"],rr["b"]],
                 scaled_F_r=singular,scaled_F_r_rank=int(np.linalg.matrix_rank(singular)),scaled_F_r_condition=cond,
                 scaled_Jq_sv_rad=sv,scaled_Jq_rank=int(np.count_nonzero(sv>1e-12)),
                 scaled_Jq_condition=None if sv[-1]<1e-12 else sv[0]/sv[-1],
                 D_local_type="非零角光滑导数" if d is not None else "E0角幅分别单侧；本布局D的方向导数恒零",
                 output_rows=["r_L","r_R","q_L","q_R","D"],
                 units_by_x=["deg/mm"]*3+["deg/deg"]*3,derivatives_display=jphys*units,
                 one_window_linear_change_deg=np.rad2deg(jphys*WINDOW),
                 foot_y_or_z_derivative_own_r_deg_mm=np.rad2deg(rr["Jfoot_r_yz"]*.001))
    return metrics

def package_a(old, study, unique):
    feet,track=study.bd[2],study.bd[1].track
    assert track==TRACK and np.array_equal(feet,[[0.,-.125,.05],[0.,.125,.05]])
    ex=legacy.j(legacy.jm/"实体_路径变换同帧扳手和轮式定姿.json")
    archive={g:next(f for f in ex["paths"][g]["selected"] if f["global_sample"]==64) for g in "LR"}
    archive["E0"]=ex["paths"]["L"]["selected"][0]
    assert np.max(abs(archive["E0"]["body_pose_original_m_rad"]-np.array([0,0,0,0,0,.8])))<1e-12
    base=[]; verification=[]
    for tag,f in archive.items():
        body=np.asarray(f["body_pose_original_m_rad"])
        actual=[]
        for foot in "LR":
            s=f["actual"][foot]
            RS=np.array(s["footplate"]["R_world_from_local"])
            RI=np.array(s["Roll_Pitch_carrier"]["R_world_from_local"])
            v=RS.T@RI
            actual.append(math.atan2(v[2,1],v[1,1]))
        for mirror in (False,True):
            k = int(tag=="R")^mirror
            if mirror and tag=="E0":
                continue
            x=body*BODY_MIRROR if mirror else body
            rr=closed_roll(x,feet,track)
            reference=-np.array(actual)[::-1] if mirror else np.asarray(actual)
            error=max(abs(rr["r"]-reference))
            assert error<5e-8
            payload=derivative_rows(f["frame_id"]+("/strict_reflect" if mirror else ""),k,x,rr)
            payload.update(group=tag,mirror=mirror,archived_r_rad=reference,r_regression_error_rad=error)
            if tag=="E0":
                assert np.max(abs(rr["Jq"][0]+rr["Jq"][1]))<1e-12
                # Each absolute angle response is |Jq_i v| for t->0+.
                payload["E0_abs_single_side"]="D+(v)=abs(Jq_support v)-abs(Jq_weak v)=0; individual absolute angles have a cusp."
            base.append(payload)
            if tag=="E0":
                continue
            same=[p for p in unique if p["group"]==tag and p["physical_support"]=="LR"[k]]
            seed=next(p for p in same if np.max(abs(p["delta_world_rotvec_and_xyz"]))==0.)
            assert np.max(abs(seed["body"]-x))<1e-12
            directions=np.array([np.r_[p["body"][[0,1,5]]-x[[0,1,5]],
                                       Rotation.from_matrix(rotation(p["body"])@rr["R"].T).as_rotvec()]
                                 for p in same])
            for idx,delta in enumerate(directions):
                if np.max(abs(delta))<1e-12:
                    continue
                nonzero=np.flatnonzero(abs(delta)>1e-11)
                p=same[idx]
                next_roll=closed_roll(p["body"],feet,track)
                measured=np.r_[next_roll["q"]-rr["q"],D_value(next_roll["q"],k)-D_value(rr["q"],k)]
                local=np.r_[rr["Jq"]@delta,J_D(rr,k)@delta]
                antipode=np.flatnonzero(np.max(abs(directions+delta),axis=1)<1e-11)
                central=None; central_error=None
                if len(antipode) and delta[nonzero[0]]>0:
                    back=closed_roll(same[antipode[0]]["body"],feet,track)
                    central=.5*np.r_[next_roll["q"]-back["q"],D_value(next_roll["q"],k)-D_value(back["q"],k)]
                    central_error=central-local
                verification.append(dict(group=tag,side="LR"[k],kind="单轴" if len(nonzero)==1 else "多轴组合",
                    directions=[NAMES[n] for n in nonzero],baseline_source_line=seed["source_line"],
                    compared_source_line=p["source_line"],compared_id=p["row_id"],source_stop=p["stop"],
                    opposite_source_line=same[antipode[0]]["source_line"] if len(antipode) else None,
                    delta_mm_and_deg=np.r_[1000*delta[:3],np.rad2deg(delta[3:])],
                    measured_qL_qR_D_deg=np.rad2deg(measured),derivative_prediction_deg=np.rad2deg(local),
                    one_side_error_deg=np.rad2deg(measured-local),
                    signed_unit_secant_display=np.rad2deg(measured)/(1000*delta[nonzero[0]] if nonzero[0]<3 else np.rad2deg(delta[nonzero[0]])) if len(nonzero)==1 else None,
                    signed_unit_local_display=np.rad2deg(local)/(1000*delta[nonzero[0]] if nonzero[0]<3 else np.rad2deg(delta[nonzero[0]])) if len(nonzero)==1 else None,
                    centered_qL_qR_D_deg=None if central is None else np.rad2deg(central),
                    central_error_deg=None if central_error is None else np.rad2deg(central_error),
                    q_rad=next_roll["q"],D_deg=np.rad2deg(D_value(next_roll["q"],k))))
    j("A_局部双足灵敏度.json",base)
    tab("A_既有扰动割线.csv",verification)
    return base,verification

def pressure_support(loc,area):
    """All ordering-boundary normals of the capped finite-cell centroid set."""
    xy=np.asarray(loc)[area>0,:2]
    weight=np.asarray(area)[area>0]*80000.
    a,b=np.triu_indices(len(xy),1)
    uv=xy[a]-xy[b]
    uv=uv[np.linalg.norm(uv,axis=1)>1e-10]
    normals=np.c_[-uv[:,1],uv[:,0]]
    angles=np.unique(np.round(np.mod(np.arctan2(normals[:,1],normals[:,0]),np.pi),11))
    ds=np.c_[np.cos(angles),np.sin(angles)]
    ds=np.r_[ds,-ds,AXES[:2,:2],-AXES[:2,:2]]
    hs=[]
    for i in range(0,len(ds),256):
        a=ds[i:i+256]@xy.T
        order=np.argsort(-a,axis=1)
        cap=weight[order]
        take=np.minimum(cap,np.maximum(W-(np.cumsum(cap,axis=1)-cap),0.))
        hs.extend(np.sum(take*np.take_along_axis(a,order,axis=1),axis=1)/W)
    return ds,np.asarray(hs),float(sum(weight))

def load_tensor(old,study,st,k,pressure):
    hp=old.hp
    sc=hp.rm.s
    _,hw=hp.augmented(st,study.spec)
    mass=np.asarray(hw["CoM_world_m"])
    floor=mass.copy(); floor[2]=0
    force=np.zeros((2,3)); force[k,2]=W
    moment_E=np.cross(floor-st["E"],force)
    M_W=np.cross(floor,force)
    g0=hp.rm.n.gravity_axis(st,.18)+hw["extra_ankle_gravity_projection_Nm"]
    c=np.einsum("lji,lji->lj",st["axes"],np.cross(floor-st["base"],force[:,None,:]))
    tau=-(g0+c)
    Q=-SIG*tau[:,0]
    _,gg,gf,*_=sc.load_setup(st)
    leg=sc.map_components(st,force,moment_E,gg,gf)[0].ravel()-hw["extra_power_Jacobian_Nm"]
    uv=(st["orientation"][k].T@(floor-st["stance"][k]))[:2]
    edge=1000*min(uv[0]+.150,.030-uv[0],uv[1]+.050,.050-uv[1])
    dirs,h,total=pressure
    i=int(np.argmin(h-dirs@uv))
    p_margin=(h[i]-dirs[i]@uv)*1000.
    strong_abs=.45*W
    # Global sum of force and moment fixes Fxy=0. Normal-only tractions
    # can realize that necessary condition. The weak-foot cells have
    # fz>=0 and sum(fz)==0, hence all fz and all tangential forces are zero.
    return dict(CoM_world_m=mass,CoP_floor_m=floor,support_local_xy_mm=uv*1000,
                contact_N_LR=force[:,2],contact_force_LR_N=force,contact_moment_about_world_origin_LR_Nm=M_W,
                contact_moment_E_LR_Nm=moment_E,ankle_world_axes=st["axes"],ankle_world_origins_m=st["base"],
                foot_gravity_axis_LR_Nm=g0,contact_axis_LR_Nm=c,foot_axis_demand_LR_Nm=tau,Q_roll_LR_Nm=Q,
                net_pitch_LR_Nm=tau[:,1],leg_axial_Nm=leg,leg_margin_Nm=11.16-max(abs(leg)),
                limiting_leg_axis=["L_M1","L_M2","L_M3","L_M4","R_M1","R_M2","R_M3","R_M4"][np.argmax(abs(leg))],
                pitch_margin_Nm=16.-max(abs(tau[:,1])),cop_edge_mm=edge,cop_margin_mm=edge-5.,
                pressure_centroid_margin_mm=p_margin,pressure_limiting_direction=dirs[i],
                total_pressure_capacity_N=total,net_circle_friction_necessary_margin_N=strong_abs,
                weak_cells="非负逐格法向合计为0，按μ界每格三向均为0",
                weak_zero_resultant=bool(abs(force[1-k]).max()==0.),
                abs_Q_support_Nm=abs(Q[k]),contact_level="同点净接触必要条件；不构造新格力见证")

def package_b(old,study,unique):
    feet,track=study.bd[2],study.bd[1].track
    outcomes=[]
    pr=pressure_support(*study.board)
    j("B_有限承压支撑方向.json",dict(direction_count=len(pr[0]),directions=pr[0],limits_m=pr[1],
                                      capacity_N=pr[2],load_N=W,roof_kPa=80))
    proofs={r["frame_id"]:r for r in read_csv(SOURCE_E) if r["proof"]=="independent"}
    old_history=legacy.j(TU/"G2_初筛计数.json")
    eps=1e-7
    for r in unique:
        side=r["physical_support"]
        k=int(side=="R")
        rr=closed_roll(r["body"],feet,track)
        gg, st=geometry(old,study,r["body"],rr)
        compat=D_value(rr["q"],k)
        a=dict(row_id=r["row_id"],group=r["group"],physical_support=side,source_line=r["source_line"],
               pose_key=r["pose_key"],strict_mirror_id=r["strict_mirror_id"],branch=BRANCH,body_pose=r["body"],
               source_delta_mm_deg=np.r_[1000*r["delta_world_rotvec_and_xyz"][:3],np.rad2deg(r["delta_world_rotvec_and_xyz"][3:])],
               original_first_stop=r["stop"],replay_class="同点后处理" if r["stop"] else "同点独立复算",
               r_physical_rad=rr["r"],q_mirrored_rad=rr["q"],D_rad=compat,D_deg=np.rad2deg(compat),**gg)
        a["fully_archived_contact"] = None
        a["actuator_layer"] = a["contact_layer"] = "未知"
        blocks=[]
        load={}
        if st is None:
            blocks.append("下部原分支" if not gg["lower_ok"] else "上部闭环原根" if not gg["upper_ok"] else "原分支无解")
            a.update(closure_layer="受阻",motion_layer="受阻",physical_angle_grade="仅Yaw锁定平面角，未证明整腿闭合")
        else:
            margin=old.u.s.geometry_margin(st)
            active_vector=st["motor_deg"].reshape(-1)
            max_active=float(abs(active_vector).max())
            margin["active49_deg"]=49.-max_active
            margin["level_sole_deg"]=1e-6
            margin["sole_height_mm"]=(1e-7-np.max(abs(st["pressure_lowest_m"])))*1000
            blocks=[s for s,m in margin.items() if m<(-1e-7 if s!="active49_deg" else -eps)]
            closure_ok=margin["closure_mm"]>=-eps and margin["yaw_deg"]>=-eps
            a.update(closure_layer="通过" if closure_ok else "受阻",motion_layer="受阻" if blocks else "通过",
                     physical_angle_grade="闭式原分支",kinematic_margins=margin,
                     active_deg=active_vector,active49_deg=margin["active49_deg"],
                     theta10_deg=margin["theta_deg"],lowest_wheel_gap_mm=float(st["wheel_gaps"].min()*1000),
                     foot_gap_mm=st["pressure_lowest_m"]*1000,original_legacy_active50_stop=margin["active_deg"]<-1e-7)
            if closure_ok:
                load=load_tensor(old,study,st,k,pr)
                a.update(load)
                assert np.isfinite(load["Q_roll_LR_Nm"]).all()
                assert abs(load["Q_roll_LR_Nm"][1-k])<1e-10
                # Evidence recorded independently even after failed angle windows.
                tor_block=[s for s in ("leg_margin_Nm","pitch_margin_Nm") if load[s]<-eps]
                ct_block=[s for s in ("cop_margin_mm","pressure_centroid_margin_mm",
                                      "net_circle_friction_necessary_margin_N") if load[s]<-eps]
                blocks+=tor_block+ct_block
                a.update(actuator_layer="受阻" if tor_block else "通过",
                         contact_layer="受阻" if ct_block else "通过",
                         all_nonroll_pass=not blocks)
                d=compat
                sign_positive=bool(np.sign(rr["q"][k])*load["Q_roll_LR_Nm"][k]>0)
                valid_bound=d>=0. and sign_positive
                hard=12*d+18.75*d*d if valid_bound else None
                gap=max(0.,load["abs_Q_support_Nm"]-hard) if valid_bound else None
                a.update(increase_bound_scope=("历史镜像双簧：两端≤120 N；角域内可松弛，Q的向上增量" if valid_bound else "历史单侧界失效"),
                         weak_exact_Nm=0.,spring_bound_angle_rad=d if valid_bound else None,
                         spring_bound_increment_Nm=hard,strong_gap_bound_Nm=gap,
                         both_feet_max_error_lower_Nm=gap/2 if valid_bound else None,
                         sign_of_Q_times_q_on_support=float(np.sign(load["Q_roll_LR_Nm"][k]*rr["q"][k])))
                seed=np.max(abs(r["delta_world_rotvec_and_xyz"]))==0
                if seed:
                    f=f"C-{r['group']}-balanced-2/{r['group']}/064"+("/strict_reflect" if side!=r["group"] else "")
                    a["archive_frame_id"]=f
                    wit=proofs[f]
                    a["fully_archived_contact"]=dict(frame_id=f,file=str(SOURCE_E),proof=wit["proof"],
                         pressure_peak_kPa=float(wit["pressure_peak_kPa"]),
                         friction_facet_fraction=float(wit["correct_friction_facet_fraction"]),
                         source_leg_margin_Nm=float(wit["leg_margin_Nm"]))
                if r["stop"] is None:
                    a["replay_vs_archive_r_max_rad"]=max(abs(rr["q"]-r["q_rad"]))
                    a["replay_vs_archive_leg_max_Nm"]=max(abs(load["leg_axial_Nm"]-r["leg_Nm"]))
                    a["replay_vs_archive_Q_max_Nm"]=max(abs(load["Q_roll_LR_Nm"]-r["Q_required_Nm"]))
                    assert a["replay_vs_archive_r_max_rad"]<1e-6
                    assert a["replay_vs_archive_leg_max_Nm"]<2e-5
                    assert a["replay_vs_archive_Q_max_Nm"]<2e-5
                    a["historical_same_nonroll_status"]=bool(a["all_nonroll_pass"])==bool(r["known_margins_pass"])
        a["blocking_reasons"]=blocks
        outcomes.append(a)
    by_id={r["row_id"]:r for r in outcomes}
    for a in outcomes:
        m=by_id[a["strict_mirror_id"]]
        assert abs(a["D_rad"]-m["D_rad"])<1e-12
        assert np.max(abs(a["q_mirrored_rad"]-m["q_mirrored_rad"][::-1]))<1e-12
        if "Q_roll_LR_Nm" in a:
            assert np.max(abs(a["Q_roll_LR_Nm"]-m["Q_roll_LR_Nm"][::-1]))<1e-8
    tab("B_逐姿态分层覆盖与约束归因.csv",outcomes)
    summary={}
    for g in "LR":
        group=[x for x in outcomes if x["group"]==g]
        audit=[x for x in group if x["motion_layer"]=="通过"]
        static=[x for x in audit if x["actuator_layer"]=="通过"]
        done=[x for x in static if x["contact_layer"]=="通过"]
        def stats(rows,key):
            if not rows or key not in rows[0]:
                return None
            lower=min(rows,key=lambda x:x[key])
            upper=max(rows,key=lambda x:x[key])
            return dict(min=lower[key],min_id=lower["row_id"],max=upper[key],max_id=upper["row_id"])
        def group_stats(rows):
            return dict(n=len(rows),D_deg=stats(rows,"D_deg"),abs_Q_Nm=stats(rows,"abs_Q_support_Nm"),
                        leg_margin_Nm=stats(rows,"leg_margin_Nm"),pitch_margin_Nm=stats(rows,"pitch_margin_Nm"),
                        active_margin_deg=stats(rows,"active49_deg"),theta_margin_deg=stats(rows,"theta10_deg"),
                        cop_margin_mm=stats(rows,"cop_margin_mm"),
                        pressure_centroid_margin_mm=stats(rows,"pressure_centroid_margin_mm"),
                        q_LR_deg=np.rad2deg(np.stack([np.min([x["q_mirrored_rad"] for x in rows],axis=0),
                                             np.max([x["q_mirrored_rad"] for x in rows],axis=0)])) if rows else None,
                        q_LR_deg_minmax_ids=[[min(rows,key=lambda x:x["q_mirrored_rad"][i])["row_id"],
                                             max(rows,key=lambda x:x["q_mirrored_rad"][i])["row_id"]] for i in range(2)] if rows else None)
        counts={k:dict(Counter(x[k] for x in group)) for k in ("closure_layer","motion_layer","actuator_layer","contact_layer")}
        limit_groups={name:[x for x in audit if name in x["blocking_reasons"]]
                      for name in ("leg_margin_Nm","pitch_margin_Nm")}
        inverted=[x for x in audit if x["D_rad"]<0.]
        invert_best=max(inverted,key=lambda x:x["leg_margin_Nm"],default=None)
        bound_min=min(done,key=lambda x:x["strong_gap_bound_Nm"],default=None)
        summary[g]=dict(total=len(group),old_first_stop=dict(Counter(str(x["original_first_stop"]) for x in group)),
            layer_status_same_point=counts,parallel_block_counts=dict(Counter(j for row in group for j in row["blocking_reasons"])),
            kinematic_actuator_individual_blocks={k:len(v) for k,v in limit_groups.items()},
            kinematic_actuator_both_block=sum(all(k in x["blocking_reasons"] for k in limit_groups) for x in audit),
            closed=group_stats([x for x in group if x["closure_layer"]=="通过"]),
            kinematic=group_stats(audit),actuator_after_kinematic=group_stats(static),contact_after_actuator=group_stats(done),
            kinematic_negative_D_count=len(inverted),
            kinematic_negative_D_best_leg=None if invert_best is None else {k:invert_best[k] for k in
                ("row_id","source_delta_mm_deg","D_deg","leg_margin_Nm","pitch_margin_Nm","abs_Q_support_Nm")},
            retained_smallest_gap_bound=None if bound_min is None else {k:bound_min[k] for k in
                ("row_id","spring_bound_angle_rad","spring_bound_increment_Nm","strong_gap_bound_Nm","both_feet_max_error_lower_Nm")},
            complete_archived_contact=sum(x["fully_archived_contact"] is not None for x in group),
            source_physical_pose_count=old_history["groups"][g]["new_poses"])
    j("B_分层覆盖与极值汇总.json",summary)
    return outcomes,summary

def package_c(results):
    choices=[]
    for g in "LR":
        ref=[x for x in results if x["group"]==g and x["physical_support"]==g and x["closure_layer"]=="通过"]
        seed=next(x for x in ref if max(abs(value) for value in x["source_delta_mm_deg"])<1e-12)
        sign=1. if g=="L" else -1.
        designated=[("基点",np.zeros(6)),("横向缩小角幅差",[0.,4.*sign,0.,0.,0.,0.]),
                    ("横向令顺序翻转",[0.,21.*sign,0.,0.,0.,0.]),
                    ("纯前移降低承载矩",[5.,0.,0.,0.,0.,0.]),
                    ("纯高度降低或改变腿矩",[0.,0.,-5.,0.,0.,0.]),
                    ("朝承载侧改变世界横滚",[0.,0.,0.,2.5*sign,0.,0.]),
                    ("横滚反方向使角幅换序",[0.,0.,0.,-2.5*sign,0.,0.]),
                    ("小幅世界偏航使角幅换序",[0.,0.,0.,0.,0.,.625*sign])]
        for title,d in designated:
            row=next(x for x in ref if np.max(abs(x["source_delta_mm_deg"]-np.asarray(d)))<1e-9)
            fields=("D_deg","abs_Q_support_Nm","leg_margin_Nm","limiting_leg_axis","pitch_margin_Nm",
                    "cop_margin_mm","pressure_centroid_margin_mm","active49_deg","theta10_deg",
                    "strong_gap_bound_Nm","blocking_reasons","q_mirrored_rad","Q_roll_LR_Nm")
            selected={k:row[k] for k in fields}
            changes={f"delta_{k}":row[k]-seed[k] for k in fields if isinstance(row[k],(float,np.floating))
                     and isinstance(seed[k],(float,np.floating))}
            choices.append(dict(comparison=title,group=g,baseline_id=seed["row_id"],row_id=row["row_id"],
                                delta_mm_deg=row["source_delta_mm_deg"],**selected,**changes))
    tab("C_角幅角矩与约束方向同帧对照.csv",choices)
    return choices

def attach_status(sects, results):
    by_id={r["row_id"]:r for r in results}
    for row in sects:
        point=by_id[row["compared_id"]]
        row.update(same_branch=point["closure_layer"],motion_window_at_neighbor=point["motion_layer"],
                   actual_limit_margins=point["kinematic_margins"],
                   first_parallel_obstacles=point["blocking_reasons"])
    tab("A_既有扰动割线.csv",sects)

def main():
    old,study=modules()
    pins=seal(old)
    unique=load_archive()
    A,sects=package_a(old,study,unique)
    B,summary=package_b(old,study,unique)
    attach_status(sects,B)
    C=package_c(B)
    assert all(sha(Path(file))==h for file,h in pins.items())
    j("ABC_零预算总账与输入指纹.json",dict(task_sha256=SEAL,inputs_before_after_sha256=pins,
        stage_counts={k:dict(search_calls=0,opt_calls=0,numeric_closure_roots=0,contact_allocation_solves=0,
                             new_world_poses=0,new_finite_difference_probes=0,CAD=0) for k in "ABC"},
        global_before=11939,global_after=11939,global_limit=24000,historical_interval_certificates=1,
        vehicle_promotions=0,archive_raw_rows=264,archived_pose_keys=256,exact_replay_poses=256,
        regressed_pose_keys=len(A),archived_secants=len(sects),decision_comparisons=len(C),
        python=sys.version,numpy=np.__version__,scipy=scipy.__version__))
    print({g:(a["layer_status_same_point"],a["kinematic"]["n"],a["actuator_after_kinematic"]["n"],
                   a["contact_after_actuator"]["n"]) for g,a in summary.items()})
if __name__=="__main__":
    main()


