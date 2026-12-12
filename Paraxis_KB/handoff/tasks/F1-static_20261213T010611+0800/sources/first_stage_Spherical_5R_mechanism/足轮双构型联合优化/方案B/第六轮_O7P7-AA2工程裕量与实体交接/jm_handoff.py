"""Export physical handoff frames without CAD access or mutation."""
from jm_paths import *
from scipy.spatial.transform import Rotation

VERSION="O7P7-AA2-JM-v1.0"
WHEEL=BASE/"第六轮_O7P7带足踝质量单足端点与驱动布置"/"450毫米AA2历史定姿参考.json"


def transform(R,x):
    return dict(R_world_from_local=R,origin_world_m=x)


def stick(anchor,other,normal):
    x=np.asarray(other)-anchor
    x/=np.linalg.norm(x)
    y=np.asarray(normal,dtype=float).copy()
    y-=x*(x@y)
    y/=np.linalg.norm(y)
    return transform(np.stack([x,y,np.cross(x,y)],axis=1),anchor)


def rigid(st):
    d=st["st"]
    gen=d["gg"]
    sole=st["orientation"]
    q=st["angles"]
    roll=Rotation.from_euler("x",q[:,0]).as_matrix()
    middle=sole@roll
    hip=d["hip"]
    CPE=rm.n.chart_of(st)["rot"]
    g=np.asarray(d["xyz"])
    out=dict(chassis=transform(gen["world_R"][0],hip.mean(axis=0)))
    for j,side in enumerate(("L","R")):
        C,Dp,P,E,W,A=g[j]
        y=-gen["norm"][0][j]
        out[side]=dict(ball_center_world_m=hip[j],
            footplate=transform(sole[j],st["stance"][j]),
            Roll_Pitch_carrier=transform(middle[j],st["base"][j,1]),
            CPE=transform(CPE[j],E),
            OC=stick(hip[j],C,y),OD=stick(hip[j],Dp,y),DP=stick(Dp,P,y),
            joints_world_m=dict(C=C,D=Dp,P=P,E=E,W=W,A=A),wheel_axis_world=gen["norm"][0][j])
    return out


def frame_export(cfg,bd,wt,r,i,version):
    g=r["state"]
    m=vals(r)
    st=u.state(cfg,bd,r["side"],r["pose"],r["lift_m"])
    f=rigid(st)
    w=[]
    for j,side in enumerate(("L","R")):
        F=np.asarray(r["installed_total_force_about_E_N"])[j]
        M=np.asarray(r["installed_total_moment_about_E_Nm"])[j]
        E=np.asarray(r["state"]["centers_C_D_P_E_W_A_m"])[j,3]
        support=f[side]["CPE"]["R_world_from_local"]
        pivots=np.asarray(g["ankle_origins_m"])[j]
        ax=np.asarray(g["ankle_axes_world"])[j]
        local=np.asarray(r["axis_distal_force_with_foot_gravity_N"])[j]
        radial=np.linalg.norm(local-np.sum(ax*local,axis=1)[:,None]*ax,axis=1)
        signed=np.sum(local*ax,axis=1)
        w.append(dict(side=side,point_E_world_m=E,ground_F_N=np.asarray(r["foot_load_N"])[j],
           foot_and_installation_on_upstream_E=dict(F_world_N=F,M_E_world_Nm=M,F_CPE_N=support.T@F,M_E_CPE_Nm=support.T@M),
           upstream_on_distal_inverse_E=dict(F_world_N=-F,M_E_world_Nm=-M),
           E_wrench_transported_to_pivots_Nm=M+np.cross(E-pivots,F),
           actual_distal_resultant_at_each_hinge_N=local,diagnostic_radial_N=radial,
           diagnostic_signed_axial_N=signed,hinge_axis_origin_world_m=pivots,hinge_axis_world=ax,
           actual_required_Roll_Pitch_Yaw_Nm=r["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"][j],
           yaw_structure_reaction_on_CPE_Nm=r["local_axis_action_on_CPE_Nm"][j][2],
           drive_output_Nm=r["ankle_active_output_Nm"][j],motor_static_proxy_Nm=r["motor_side_static_Nm"][j]))
    phase="unload" if i<=64 else "lift"
    qid=f"{version}/{r['side']}/{i:03d}"
    return dict(frame_id=qid,path_id=version,support=r["side"],global_sample=i,phase=phase,stage=r["stage"],local_node=r["node"],s=r["s"],
          lift_mm=r["lift_m"]*1000,body_pose_original_m_rad=r["pose"],actual=f,paired_ankle_local_deg=g["ankle_intrinsic_deg"],
          active_relative_deg=g["motor_angles_deg"],theta_phi_deg=g["theta_phi_deg"],legs_net_Nm=r["net_legs_Nm"],
          contact_mode="flat_dual_support" if not r["zero"] else "unloaded_foot_in_air" if r["lift_m"]>0 else "unloaded_foot_on_ground",
          interface=w,contact_R_and_CoP=dict(loads_world_N=r["foot_load_N"],CoP_world_m=r["CoP_world_m"],
            pressure_peak_kPa=r["peak_pressure_kPa"],used_grid_count=np.count_nonzero(np.asarray(r["ground_grid_N"])[:,2]>1.e-7),
            wheel_ground_gap_mm=g["W_A_floor_mm"]),
          margin_values=dict(zip(LABEL,m)),formal_margin=dict(zip(LABEL,HARD-m)),exploration_margin=dict(zip(LABEL,TARGET-m)))


def measured_crit(track):
    q={}
    numbers=np.array([vals(r) for r in track])
    anchors=[(0,"E0"),(64,"ground_zero"),(66,"lift_0.625mm"),(72,"lift_2.5mm"),(80,"lift_5mm")]
    anchors+=list(zip(np.argmax(numbers,axis=0),LABEL))
    for i,text in anchors:
        q.setdefault(int(i),[]).append(text)
    return q


def wheel_refs(cfg,bd,wt):
    cw=e.u.t.cw
    design,sc,_,law0,nt=bd
    roots={r["root"]:r["s"] for r in cw.flat_geometry_roots(design,sc,law0,nt)}
    out=[]
    # Source AA2 applied loads retained. Joint transforms come from the same
    # analytical posture anchors, each grade linked through its original sample.
    ref=read(WHEEL)
    source=e.BASE/"第六轮_OC_PE收尾扩展与足踝最低力矩"
    origin=[a for a in n.readl(source/"450毫米端点及收纳.jsonl") if a["id"]=="O7P7"]
    for q in ref:
        he=next(x for x in origin if x["grade"]==q["grade"])
        st=cw.reconstruct_state(roots[he["root"]],design,he["tested_deg"])
        migrated,hw=rm.local_state(st,wt)
        out.append(dict(frame_id=f"{VERSION}/wheel/{q['grade']}",grade_mm=q["grade"],ref=q,actual=rigid(st),
                    theta_phi_deg=st["theta_phi"],active_relative_deg=st["motor_deg"],
                    local_ankle_deg=np.rad2deg(st["angles"]),ankle_axis_origins_m=st["base"],
                    ankle_axis_world=st["axes"],interface_force_E_hardware_N=hw["extra_at_E_force_N"],
                    added_CPE_couple_Nm=hw["extra_at_E_couple_Nm"],source="previous AA2 conditioned static wheel witness, no sweep"))
    return out


def select(D,side):
    v=D[side]["chosen"]
    d=read(v["file"])
    return d if isinstance(d,list) else d["proof"]["rows"]


def handoff():
    D=read("D_双侧最终路径和取舍矩阵.json")
    cfg,bd=u.setup();wt=e.spec();old=prev()
    ca={side:select(D,side) for side in SIDES}
    final=read("E_独立审计及临界区间.json")
    model=dict(version=VERSION,geometry=cfg,hardware=wt,conventions=dict(
        world="X forward, Y lateral from L(-) to R(+), Z up; world base not identical to native CAD",
        rigid="local-to-world column transform p_world=R @ p_local + origin",
        units=dict(length="m unless suffix says mm", force="N", wrench_moment="N m",angle="deg unless suffix says rad"),
        local_ankle="indexed Roll, Pitch, locked Yaw; actual axis origins per frame. 14 mm roll-first",
        math_pose="x,y,body roll,pitch,yaw,height; rotations reproduced as explicit matrices",
        mirrored_polar_sign=[1.,-1.,1.],mirrored_local_rotation_and_torque_sign=[-1.,1.,-1.],
        active_order=s.AXES,active_mirror_permutation=e.c.MOTOR_PERM,
        wrench="on upstream CPE, receipt at E. Opposite action explicitly exported. Moment shift M_P=M_E+(E-P)×F.",
        bearing_use="transported full E wrench versus distal per-axis resultant are separate; CAD reactions need actual bearing spans and force-couple split; no equal sharing assumed"),
        per_side_path_ids={side:D[side]["chosen"]["id"] for side in SIDES})
    paths={};index=[]
    footprints=[]
    for side in SIDES:
        rr=ca[side]
        label=D[side]["chosen"]["id"]
        output=[frame_export(cfg,bd,wt,q,i,label) for i,q in enumerate(rr)]
        baseline=[frame_export(cfg,bd,wt,q,i,"archived-AA2-"+side) for i,q in enumerate(old[side])]
        for i,word in measured_crit(rr).items():
            index.append(dict(model_version=VERSION,path_id=label,frame_id=output[i]["frame_id"],labels=word,
                              before=baseline[i]["margin_values"],after=output[i]["margin_values"],
                              prev=output[max(i-1,0)]["frame_id"],next=output[min(i+1,80)]["frame_id"]))
        for x,y in zip(output,baseline):
            changed=float(abs(np.asarray(x["body_pose_original_m_rad"])-y["body_pose_original_m_rad"]).max())
            if changed>1.e-10 or np.max(abs(np.asarray(x["legs_net_Nm"])-y["legs_net_Nm"]))>1.e-7:
                footprints.append(dict(side=side,selected=x["frame_id"],archived=y["frame_id"],affected_pose=changed>1.e-10,
                    prior_affected_section=[max(0,x["global_sample"]-1),min(80,x["global_sample"]+1)]))
        reviewed=[]
        for extra in final[side]["critical_interval_checks"]:
            i=extra["index"]
            q=extra["case"]
            if not q["accepted"]:
                continue
            sample=frame_export(cfg,bd,wt,q,i,label)
            sample["frame_id"]=f"{label}/{side}/{i:03d}-mid"
            sample["previous_frame_id"]=output[i]["frame_id"]
            sample["next_frame_id"]=output[i+1]["frame_id"]
            sample["interval_interpolant"]="local midpoint of adjacent pose coordinates"
            reviewed.append(sample)
            if np.any(vals(q)>np.array([vals(z) for z in rr]).max(axis=0)+1.e-7):
                index.append(dict(model_version=VERSION,path_id=label,frame_id=sample["frame_id"],
                                  labels=["independent_intermediate_critical"],
                                  before={},after=sample["margin_values"],prev=output[i]["frame_id"],
                                  next=output[i+1]["frame_id"]))
        paths[side]=dict(selected=output,archived=baseline,additional_checked_intervals=reviewed)
    write("实体_路径变换同帧扳手和轮式定姿.json",
          dict(model=model,paths=paths,critical_frames=index,affected_frames=footprints,wheel=wheel_refs(cfg,bd,wt)))
    n.tab(HERE/"实体_临界帧与相邻区间.csv",index)
    partrows=[]
    for leg in ("L","R"):
        for part in wt["parts"]:
            partrows.append(dict(model_version=VERSION,leg=leg,component=part["part"],original_mass_kg=part["kg"],
                original_local_cg_m=np.asarray(part["offset_mm"])/1000.,original_rigid_host=part["host"],
                original_hardware_mass_evidence=part["mass_evidence"],original_position_evidence=part["cg_evidence"],
                math_reference_frame=paths["R"]["selected"][0]["frame_id"],
                critical_sample_refs=[q["frame_id"] for q in index],CAD_assembly_version=None,
                measured_mass_kg=None,measured_cg_m=None,actual_axis_origin_m=None,actual_axis_direction=None,
                actual_host=None,original_drive_ratio_efficiency=wt["drive"],actual_ratio_efficiency=None,
                original_wrench_reference="E with signed CPE action; see frame interface",actual_wrench_reference=None,
                evidence_state="待实体核验"))
    n.tab(HERE/"实体_逐件原值与待回读.csv",partrows)
    write("实体_差异返回结构.json",dict(schema_version=VERSION,
          acceptance=["matched hardware","reference axes","frame id","paired pitch and roll","clearance","load path","evidence status"],
          part_rows_columns=["part_ID","frame_id","math_version","CAD_assembly_version","original_mass_kg","actual_mass_kg",
                             "original_CG_local_m","actual_CG_local_m","axis_origin_world_m","axis_vector_world",
                             "rigid_host","gear_ratio_and_efficiency","wrench_reference","source","verification_status"],
          sweep_rows_columns=["frame_id","prev_frame","next_frame","sample_resolution","part_pair","gap_mm","intersection_mm3",
                              "support_radial_N","axial_N","overturning_Nm","coverage","evidence","view_file"],
          example_state="awaiting user forwarding and separate authorization"))
    print("handoff",len(index),"critical frames",len(footprints),"changed frames",flush=True)


if __name__=="__main__":
    with n.free_roll_model():
        handoff()

