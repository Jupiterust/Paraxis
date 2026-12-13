"""Paired mirrored ankle concepts evaluated with the same contact witness per pose."""
from joint_core import *
from joint_fixed import compact_metrics

ARCHIVE_A=s.top.HERE/"六概念固定筛选.json"
NATIVE=BASE/"第五轮_实体与载荷联合"/"SolidWorks"
B_DIR=Path("E:/solidwork_project/11_26_2026_motify/B_Theta90_Phi20_行程验证/轴向配合与优化约束")


def mirror_calibration(ledger):
    ar=next(x for x in n.read_json(ARCHIVE_A) if x["name"]=="A_CPE")
    coeff=np.asarray(ar["mechanical_parameters"]).reshape(2,2,2)
    classic=np.stack(((SIGNS*(coeff[:,:,0]+coeff[:,:,1]*STANCE_ROLL_PITCH)).mean(axis=0),
                      coeff[:,:,1].mean(axis=0)),axis=1)
    source=archive()
    calibrated=[]
    for j in (0,1):
        lhs=[];rhs=[]
        for key,scale in (("E0",3.),("ground",1.),("air",.7),("partial",1.)):
            q=source[key]
            angles=np.asarray(q["geometry"]["ankle_intrinsic_deg"])
            req=np.asarray(q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
            for side in (0,1):
                lhs.append(np.r_[scale,scale*SIGNS[side,j]*(np.deg2rad(angles[side,j])-STANCE_ROLL_PITCH[j])])
                rhs.append(scale*SIGNS[side,j]*req[side,j])
        lim=4. if j==0 else 18.
        upper_k=24. if j==0 else 42.
        res=ledger.run("bounded_shared_axis_fit",f"spring_axis/{j}",lsq_linear,np.asarray(lhs),np.asarray(rhs),
            bounds=([-lim,0.],[lim,upper_k]),tol=1.e-11,max_iter=50)
        calibrated.append(dict(x=res.x, least_squares_cost=res.cost,status=int(res.status),bounds=[[-lim,0.],[lim,upper_k]],
                               used_as="registered mirrored hypothesis; fit does not pass contact checks"))
    pairs=[classic,np.asarray([x["x"] for x in calibrated])]
    dump("镜像被动轴参数.json",dict(coordinate_sign=SIGNS,reference_intrinsic_rad=STANCE_ROLL_PITCH,
            source_A=ARCHIVE_A,classic_paired_projection=classic,calibrated_details=calibrated,
            convention="world foot rotation has opposite sign to the intrinsic coordinate at fixed CPE. "
                       "U=b*d+0.5*k*d^2, d=mirror_sign*(u-u0). Foot torque=mirror_sign*(b+k*d).",
            roll_mechanical_bounds_deg=[-30.,30.],pitch_mechanical_bounds_deg=[-110.,110.],
            yaw_locked=True,capacity_metadata="structural travel and actuator capacity are hypotheses"))
    return pairs


def passive_law(st,spec,model):
    angle=st["angles"][:,:2]
    dx=(angle-STANCE_ROLL_PITCH)*SIGNS
    value=(model[:,0]+model[:,1]*dx)*SIGNS
    assumed=np.deg2rad([30.,110.])
    return dict(torque=[[None if a else value[j,k] for k,a in enumerate(spec["active"])] for j in (0,1)],
                energy_J=(model[:,0]*dx +.5*model[:,1]*dx*dx)*np.logical_not(spec["active"]),
                mirrored_angle_rad=dx,within_turn_ranges=bool(np.all(abs(angle)<=assumed+1e-9)),
                travel_remaining_deg=np.rad2deg(assumed-abs(angle)),parameters=model)


def combined_margin(metrics,spec):
    if not all(spec["active"]) or not metrics.get("accepted"):return None
    foot=np.asarray(metrics["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,:2]
    return 1.-float(np.linalg.norm(foot/np.asarray(spec["cap"]),axis=1).max())


def motor_evidence():
    files=[NATIVE/"P0_02_关节安装面与质量.json",NATIVE/"P0_02_质量惯量.csv",
           B_DIR/"B_简化几何尺寸表.csv",B_DIR/"B_统一坐标_轴线肩面安装面.csv"]
    footprint=[]
    if files[-1].exists():
        raw=n.read_csv(files[-1])
        for r in raw:
            if any(str(v) in ("J1","J5","M3","M4") for v in r.values()):
                footprint.append(r)
    orig=BASE/"第六轮_R6-1基线回归"/"R6-1_统一验收配置.json"
    dump("电机关节总成证据与持续验证口径.json",
         dict(archived_each_kg=.78,eight_kg=6.24,original_mass_report="user-provided single motor measurement",
              lower_level_calibration=n.read_json(orig)["model_mass"],
              check_status="no audited weighing record found documenting adapters, output flange, retention and fasteners",
              included_output_adapter=None,included_mount_fasteners=None,included_output_fasteners=None,
              motor_assembly_actual_external_dimensions_mm=None,
              legacy_cad_envelope_cylinder_mm=[106,40],legacy_cad_interface_rows=footprint,
              references={str(f):n.digest(f) for f in [orig,*files] if f.is_file()},
              proposed_measurement=dict(torque_point="output shaft or foot-interface brake after reduction with traceable reaction torque transducer",
                   conditions="separate positive/negative torque and joint positions; log output speed, repeated dual-axis load and both mount orientations",
                   speed_measurement="output rpm and sign; include zero-speed holding after the drive reaches its current control mode",
                   duration="retain imposed hold time and time to thermal equilibrium or protection threshold; no substitute peak, stall or current-limit torque",
                   thermal="record voltage, RMS phase current and winding/case temperature, ambient temperature, mounting material and heat sink/airflow",
                   parts="weigh a complete installed joint and the motor/adapter/output flange/bolts/brackets separately; document calibrated balance and CG location"),
              actual_ankle_sustained_rating_status="unknown, 2/5 and 16/21 N m are mathematical capacity hypotheses",
              actual_output_axis="native ankle coordinate dictionary, Roll-first with 14 mm offset; detailed bracket, shaft, and mounting section undefined"))


def concept_run():
    assert read("阶段I回归与传力核对.json")["ok"]
    ledger=Ledger("concept","四类镜像模型")
    models=mirror_calibration(ledger)
    a=archive()
    work=[(n0,a[n0]) for n0 in ("E0","ground","air","partial")]
    eligible=[x for x in n.readl(HERE/"15kg限额内姿态重选.jsonl") if
            x.get("unconstrained_result",{}).get("accepted") and not x["left_raise_m"]]
    eligible.sort(key=lambda r:r["unconstrained_result"]["peak_Nm"])
    if eligible:
        r=eligible[0]
        work.append(("refined_ground",dict(pose=r["optimized_pose"])))
    mass_cases=[(15.,11.16), (15.,13.), (14.,11.16), (13.,11.16)]
    lower={}
    for ms in (14.,13.):
        pool=[r for r in n.readl(HERE/f"{ms:g}kg限额内姿态重选.jsonl")
              if r.get("unconstrained_result",{}).get("accepted")]
        if pool:
            r=min(pool,key=lambda x:x["unconstrained_result"]["peak_Nm"])
            lower[ms]=r["optimized_pose"]
    dump("四类概念固定姿态登记.json",dict(conditions=mass_cases,common=[x[0] for x in work],
          lower_mass_best=lower,purpose="test fixed concepts on common lower mass refinements, no additional posture optimization"))

    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for spec in CONCEPTS:
            model=models[spec["variant"]-1]
            for total,cap in mass_cases:
                items=work+([("mass_refined",dict(pose=lower[total]))] if total in lower else [])
                for stage,row in items:
                    st=prepared(row,des,sc,feet,law,neutral)
                    if s.strict(st,airborne_left=stage=="air"):
                        continue
                    passive=passive_law(st,spec,model)
                    want_zero=(stage in ("ground","air","refined_ground","mass_refined"))
                    fit=fit_pressure(ledger,f"{spec['id']}/{total:g}/{cap:g}/{stage}",st,des,law,
                        cap=cap,total=total,zero=want_zero,
                        abs_limits=spec["cap"],concept=spec,passive=passive,
                        min_initial=stage=="E0",objective="left" if stage=="partial" else "peak",
                        certificate=stage in ("E0","ground","refined_ground"))
                    margin=combined_margin(fit,spec)
                    # Explicitly record the simultaneous pair. An ellipse is
                    # only a diagnostic capacity proxy, not a product rating.
                    accepted=bool(fit.get("accepted") and passive["within_turn_ranges"] and
                            (margin is None or margin>=-1e-7) and
                            np.max(abs(fit.get("passive_residual_Nm",np.full((2,2),100.))))<=.02000001)
                    out=dict(concept=spec["id"],family=spec["kind"],total_kg=total,leg_cap=cap,stage=stage,pose=row["pose"],
                             lift_m=row.get("lift_m",0.),contact_zero_required=want_zero,axis_capacity=spec["cap"],
                             model=spec,passive_law=passive,elliptic_combination_margin=margin,model_pass=accepted,
                             proof_scope="local CPE with assumed added parts; no bench holding, no detailed support structure",
                             **compact_metrics(fit))
                    if stage=="E0" and total==15.:out["pressure_certificate"]=fit.get("pressure_and_traction_certificate")
                    append("四类足踝同参数验收逐案.jsonl",out)
            print(spec["id"],"concepts calls",ledger.count,flush=True)
    motor_evidence()


if __name__=="__main__":
    concept_run()

