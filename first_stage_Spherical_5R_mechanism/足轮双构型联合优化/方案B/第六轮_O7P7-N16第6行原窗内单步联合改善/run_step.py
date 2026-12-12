"""Run the approved single endpoint; only C can add solver calls."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from step_c import *

def assess(r,src,calc,archive,k,appendix,answer,frames,positions,angles,ctx,z,edge,M):
    des=ctx[1][0]
    model=ctx[-1]
    st=assembled(positions[1],angles,k,src["body_target"],des,M)
    fc=M.foot_geometry(st,model,False)
    if any(t["k"]["stop"] for t in fc):
        answer.update(pass_=False,why="N16 同支闭环或退化")
        return answer,st,fc
    n16_box=n16_branch_guard(M,model,fc,archive)
    motor_start=vec(archive["joint_deg"])
    shaft_start=vec(archive["ankle_deg"]).ravel()
    motors=st["motor_deg"]
    shaft_new=np.r_[tuple(q["angle_deg"] for q in fc)].ravel()
    dg=mx(np.r_[np.rad2deg(st["angles"][:,0]),np.rad2deg(st["angles"][:,2])])
    p=src["body_target"]
    body=z.body_pose(st)
    ref=src["pose_reference"]; fret=src["sole_reference"]
    pos=(body-vec(ref))[[0,1,5]]
    err_rot=(rotation_of(body)*rotation_of(ref).inv()).as_rotvec()
    foot=st["stance"]-vec(fret)
    assert mx(st["pressure_lowest_m"]-answer["foot_gaps_m"])<1e-12
    wheels=z.all_wheels(st,des)
    st["wheel_gaps"]=np.array([w["contact_gap_m"] for w in wheels]).reshape(2,2)
    floor_r=mx([wheels[i]["contact_gap_m"] for i in KEEP])
    opening=min(vec(wheels[1]["contact_xyz_m"])[:,2])
    assert mx(vec(archive["g_foot"])-archive["feet_gap_m"])<1e-12
    # Position and orientation reconstruction: signed world increments.
    p_delta=(body-vec(src["body_start"]))[[0,1,5]]
    p_nom=src["v0"][:3]*src["lambda_target"]
    C0=[]
    for i,S in enumerate(positions[0]):
        u=(S["E"]-S["C"])/k["CE"]
        C0.append(np.column_stack((u,[0,1,0],np.cross(u,[0,1,0]))))
    cpe_rd=np.array([Rotation.from_matrix(a@b.T).as_rotvec() for a,b in zip(frames,C0)])
    cmd_cpe=np.array([[0,src["left_CPE_turn_rad"],0.],[0.,0.,0.]])
    cmd_r=np.array([Rotation.from_matrix(yrot(c[1]).as_matrix()) .as_rotvec() for c in cmd_cpe])
    cmd_err=max(Rotation.from_rotvec(rd).inv().__mul__(Rotation.from_rotvec(cc)).magnitude() for rd,cc in zip(cpe_rd,cmd_r))
    body_err=(rotation_of(body)*rotation_of(src["body_start"]).inv()).magnitude()
    leg_res=[]
    for Q in positions[1]:
        O,C,D,P,E=(Q[v] for v in ("O","C","D","P","E"))
        leg_res.extend(np.array([np.linalg.norm(C-O),np.linalg.norm(D-O),np.linalg.norm(P-C),
            np.linalg.norm(P-D),np.linalg.norm(E-C)])-np.array([k["OC"],k["OD"],k["CP"],k["DP"],k["CE"]]))
    psole=max(mx(st["orientation"][:,2]-UP),0)
    soledge=np.array([min((st["stance"][i]+answer["profile"][s])[:,2]) for i,s in enumerate("LR")])
    leg_sine,sigma,_=M.hp.u.s.phase_margin(st)
    checks=[]
    endpoint_bounds=dict(body_margin_world_mm=1000*(.02-abs(pos)),body_rotation_margin_deg=3.-abs(np.rad2deg(err_rot)),
        sole_margin_world_mm=1000*(.020-abs(foot)),leg_axis_margin_deg=49-abs(motors),
        theta_margin_deg=10-abs(st["theta_deg"]-90),ankle_range_deg=vec([30.,110.,.05])-abs(np.rad2deg(st["angles"])),
        leg_transmission_sine_margin=leg_sine-.012,upper_singular_margin=sigma-.001,
        ground_proxy_m=np.min(st["st"]["xyz"][:,:3,2])-(.007-5e-5))
    for label,x in endpoint_bounds.items():
        if np.min(x)<=1e-6:checks.append(label)
    old_space=archive["full_geometry"]["foot"]
    spatial=[]
    for i,(item,old) in enumerate(zip(fc,old_space)):
        item["f"]["neighbor"]=fc[1-i]["f"]
        item["f"]["node"]=None
        space_body=M.cd.geometry(model["LR"[i]],item["f"],item["k"],model["LR"[1-i]])
        sp=dict(wheel=space_body["min_wheel"],cpe=space_body["min_cpe"],tight=space_body["min_overall"],
                pins=M.cd.pins(model["LR"[i]],item["f"],item["k"]),
                hits=[q for q in space_body["axis_hits"] if q["solid_proxy_witness"]],
                segmented=space_body["segment_tight"],structure=space_body["structure_tight"],
                min_side_mm=space_body["min_side_mm"],
                fully_crossed=all(q["full_cross"] for q in space_body["crossing"]))
        bridge=[v for v in space_body["mounts_and_tools"] if v["obstacle"].startswith("CPE") and v["piece"]=="横桥试算"]
        record=dict(side="LR"[i],exact_rod_length_residual_m=item["resolution"]["rod_m"],
                    B_min=item["resolution"]["min_B"],A_sigma_min=item["resolution"]["min_A"],
                    N16_branch=item["k"]["assembly_sign"],motion_deg=item["angle_deg"],geometric_witness=sp,
                    old_tight=old["spatial"]["structure"],bridge_cpe=min(bridge,key=lambda x:x["residual_proxy_lower_mm"]),
                    conditional="模型包络未分离，实体间隙及实际轴止挡待证")
        if sp["hits"] or sp["min_side_mm"] is None or sp["min_side_mm"]<=0 or item["resolution"]["rod_m"]>1e-6 \
              or min(item["resolution"]["min_B"],item["resolution"]["min_A"])<=1e-11 or item["resolution"]["power_W"]>1e-8:
            checks.append("N16实体代理或分支 "+str(i))
        spatial.append(record)
    step=src["lambda_target"]
    # Compare all 24 physical coordinates in the original chart. The free
    # airborne rotor's zero entry means unspecified relative angle.
    inc=np.zeros(24);inc[:3]=p_delta
    inc[3:6]=(rotation_of(body)*rotation_of(src["body_start"]).inv()).as_rotvec()
    inc[6:14]=st["st"]["q"].ravel()-np.column_stack((vec(calc["tangent"]["points"][0]["q_phi_rad"]).tolist()+vec(calc["tangent"]["points"][1]["q_phi_rad"]).tolist(),np.full(4,np.pi/2))).ravel()
    inc[15]=cpe_rd[0,1];inc[18]=cpe_rd[1,1]
    for row in answer["phase"]:inc[20+WKEY.index(row["key"])]=row["delta_phase_rad"]
    delta_xyz=st["stance"]-vec(archive["sole_xyz"])
    err_end_by_patch=max(mx(s["aggregate_residual_m"]) for s in answer["phase"])
    for sd in answer["phase"]:
        saved=wheels[WKEY.index(sd["key"])]["contact_xyz_m"]
        assert mx(vec(saved)-[q["end_ground_point_m"] for q in sd["materials"]])<1e-11
    if max(abs(mx(pos)-.02),0)<1e-8:checks.append("机身窗过近")
    if max(mx(leg_res),0)>5e-5 or floor_r>1e-7 or opening<=1e-8 or min(soledge)<=1e-8 \
            or psole>1e-8 or mx(soledge-st["pressure_lowest_m"])>=1e-7 or err_end_by_patch>1e-6:
        checks.append("闭环／地面／滚动")
    if mx(p_delta-p_nom)>1e-7 or max(cmd_err,body_err)>1e-8:
        checks.append("方向独立输入")
    if np.min([answer["raw_improvement"]["G_bound_mm"][0],answer["raw_improvement"]["D_bound_mm"][0]])<=0:
        checks.append("保守实际联合改善")
    answer.update(pass_=not checks,stop=checks,actual=dict(p=body,physical_nominal_mm=1000*p_nom,physical_readback_mm=1000*p_delta,
                  cpe_command_rotvec=cmd_cpe,cpe_return_rotvec=cpe_rd,body_rotation_error_rad=body_err,
                  cpe_command_error_rad=cmd_err,foot_R=st["orientation"],foot_m=st["stance"],wheel_geom=wheels,
                  body_offset_mm=1000*pos,body_offset_deg=np.rad2deg(err_rot),foot_position_delta_mm=1000*foot),
        roundtrip=dict(leg_closure_residual_m=leg_res,rolling_residual_m=err_end_by_patch,
            sole_material_plane_error_m=mx(st["pressure_lowest_m"]-soledge),sole_normal_error=psole,
            all_loaded_wheel_contact_max_m=floor_r,WA_L_each_tread_positive_min_m=opening,
            independent_mapping_pos_max_error_m=mx(p_delta-p_nom),endpoint_absolute_window_values=endpoint_bounds),
        space=spatial,N16_closed_branch_whole_segment=n16_box,secant=dict(
            columns=src["columns"],displacement=inc,per_unit_lambda=inc/step,first_order=step*answer["tangent"]["physical"],
            delta_between_actual_and_first_order=inc-step*answer["tangent"]["physical"],
            sole_world_displacement_mm=1000*delta_xyz,
            sole_delta_from_first_order_mm=1000*(delta_xyz[:,[0,2]]-step*answer["tangent"]["sole_rate_XZ"]),
            leg_angles_deg=motors,curve_angles_deg=shaft_new,leg_end_minus_start_deg=motors-motor_start,
            curves_end_minus_start_deg=shaft_new-shaft_start,
            curve_delta_from_first_order_deg=shaft_new-shaft_start-np.rad2deg(step*answer["tangent"]["N16_angle_rate_rad_per_lambda"]),
            cause="原两圆符号根在全段保有正余量，左右CPE旋转严格来自同一输入函数，端点独立从同支闭式增量恢复。全段N16判别式正，角度按原物理轴相位展开。"),
        physical_geometry_gate=dict(continuation_only="核同支与理想滚动关系，窗口／禁碰／承载逐项仅有两端验证",
            solid_stop="未查见新增禁碰交体证据，约 -0.344 mm 横桥保守未分离留待实体",
            n16_field_limits="同数学传动支、局部方向及几何门限；机械真实止挡角未知"))
    return answer,st,fc

def run():
    r,src,calc,start,k,loads,appendix=preflight()
    r.attach()
    sys.path.insert(0,str(III))
    import phase3 as z
    import phase3_edge as edge
    M=z.m
    input_file=M.hp.u.PRIOR/"执行登记与输入指纹.json"
    cfg=next(q for q in r.j(input_file)["geometries"] if q["id"]=="O7P7")
    des,sc,feet=M.hp.u.c.build(cfg)
    spec=M.hp.jm.e.spec()
    model=port_shape(r,appendix,k)
    assert mx(vec(des.lengths)-[k["OC"],k["OD"],k["CE"],k["DP"]])<1e-12
    assert abs(des.wheel_ratio-k["w"])<1e-12 and mx(des.caster_offset-k["aux"])<1e-12
    ctx=(cfg,(des,sc,feet,None,None),spec,None,None,model)
    r.finish()
    au=read("A_签批指纹与唯一目标.json")
    au["dependency_prepare_and_import"]=list(r.actual.values())
    save("A_签批指纹与唯一目标.json",au)
    for i, side in enumerate("LR"):
        basis=yrot(np.deg2rad(start["geom"]["st_ankle_deg"][i][1])).as_matrix()
        for k0 in ("W","A"):
            pp=calc["tangent"]["points"][i]
            assert mx(basis.T@(vec(pp[k0])-pp["E"])-model[side]["neutral_joints"][k0])<1e-12
    answer,FR,P,angles=construct(r,src,calc,start,k,appendix)
    answer,st,fc=assess(r,src,calc,start,k,appendix,answer,FR,P,angles,ctx,z,edge,M)
    save("B_唯一新端点几何与误差.json",answer)
    print("B gate",answer["pass_"],answer["stop"],answer["raw_improvement"]["G_bound_mm"],
          answer["raw_improvement"]["D_bound_mm"],flush=True)
    calls=[];results=[]
    if answer["pass_"] and "--review-b-only" not in sys.argv:
        calls,results=stat(M,z,edge,None,ctx,st,fc,answer,k)
        print("C",[(x["pass_"],x.get("controls")) for x in results],flush=True)
    r.finish()
    save("执行账及输入终检.json",dict(A_calls=0,B_calls=0,C_calls=len(calls),new_pose_count=1,
        B_route="两圆原根、N16 原支闭式",no_additional_explicit_pose=True,interval_box_calls=0,prior=12365,cumulative=12365+len(calls),
        C_records=calls,verified_sources=len(r.actual),inputs=list(r.actual.values()),
        certified_original_model=1,robot_promotions=0,stop=True))

if __name__=="__main__":
    run()

