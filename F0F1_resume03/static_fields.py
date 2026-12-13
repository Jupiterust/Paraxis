import csv,json,io,numpy as np
from pathlib import Path
from legacy_terms import rx as Rx,ry as Ry,EZ as Z
POSE_SHA="D8548BB769E0F252657091E9F7A032EACDF96017D3CDA105704491446D79B7C7"
BRANCH_SHA="2D3B909783017D9D6E6541D1DFA1D0C47770BDE101518162A781C042A9BB3866"
def base_inputs(src):
    design_spec,blob=src.named("执行登记与输入指纹.json","O7P7 frozen design parameters")
    design=next(r["source_record"] for r in json.loads(blob)["geometries"] if r["id"]=="O7P7")
    branch_path=src.base/"第六轮_O7P7左母起步首分段_闭环装配分支与传力区间证书"/"冻结几何常数与已归档点值.json"
    check=json.loads(src.read(branch_path,BRANCH_SHA,"independent archived leg/chart sides"))
    row=np.array(check["design_row"])
    lengths=np.array(check["design_lengths_m"])
    signs=src.signs
    assert signs[2]==check["p_forward_branch"]
    assert np.max(abs(lengths*1000-np.array(design["params"][:4])))<2e-10
    assert np.max(abs(row[[4,5,6,10,11,12]]-np.array(design["params"][4:])))<1e-12
    ddata=dict(lengths=lengths,row=row,track=design["track"],side=signs,radius=row[5]/1000,
               aux_radius=row[11]/1000,wheel_ratio=row[6],caster_offset=row[[10,12]]/1000)
    pose_file=src.base/"第五轮_实体与载荷联合"/"数值研究"/"第五轮_CAD数学姿态交换.json"
    known=json.loads(src.read(pose_file,POSE_SHA,"direct 800_parallel two-side static ankle reference"))
    snap,=[q for q in known["poses"] if q["label"]=="800_parallel"]
    assert known["legs_order"]==["L","R"] and snap["body_center_mm"]==[38.,0.,800.]
    arr=np.array(snap["points_C_D_P_E_W_A_mm"])*1e-3
    cpe=arr[:,3]-arr[:,0]
    cpe/=np.linalg.norm(cpe,axis=1,keepdims=True)
    y=-np.array(snap["leg_plane_normal"])
    rest=np.stack((cpe,y,np.cross(cpe,y)),axis=-1)
    assert np.max(abs(rest@rest.transpose(0,2,1)-np.eye(3)))<2e-12
    a=src.a

    f0=src.source_json("S13","F0 physical source and signed original comparison")
    f1=src.source_json("S06","F1 archived +16 mm physical source and original comparison")
    assert np.max(abs(np.array(f0["x_world_m_rad"])-a["pose"]))<=1e-13
    assert np.max(abs(np.array(f1["pose_attempted_m_rad"])-a["pose"]))<=1e-13
    for k,v,w in (("F0",f0["geometry"]["foot_xy_m"],a["kinds"]["F0"]["sole"]),
                  ("F1",f1["target_foot_world_m"],a["kinds"]["F1"]["sole"])):
        v=np.asarray(v);w=np.asarray(w)
        assert v.shape in ((2,2),(2,3)) and np.max(abs(v-w[:,:v.shape[1]]))<1e-12,k
    assert a["kinds"]["F0"]["sole"][1]==[0.,.125,.055] and a["kinds"]["F1"]["sole"][1]==[.016,.125,.050]
    appendix=src.source_json("T15","stage-I frozen original-axis attachment index")["appendix"]
    aps={int(r["id"]):Path(r["path"]) for r in appendix}
    for item in appendix:
        if int(item["id"]) in (15,24,25,33,34):
            assert item["actual"]==item["expected"] and item["match"] is True
    hand=json.loads(src.archived(aps[15],"N16 original feet and native E0 rigid transforms"))
    neutral=hand["paths"]["L"]["selected"][0]
    assert neutral["frame_id"]=="C-L-balanced-2/L/000"
    assert neutral["body_pose_original_m_rad"]==[0.,0.,0.,0.,0.,.8]
    maps=json.loads(src.archived(aps[24],"N16 signed installation map"))["maps"]
    table=list(csv.DictReader(io.StringIO(src.archived(aps[25],"N16 axle, eye, zero and branch rows").decode("utf-8-sig"))))
    material=json.loads(src.archived(aps[33],"A-board retained material perimeter source"))["features"]
    stock_ref=json.loads(src.archived(aps[34],"carrier stock input linkage"))
    stock_path,=[Path(q) for q in stock_ref["inputs"] if q.endswith("AA2_研究外形定义.json")]
    stock=json.loads(src.archived(stock_path,"carrier and CPE proxy stock"))["stock_mm"]
    e0=src.source_json("S14","original bilateral N16 E0 ankle coordinates and sole transform")["geometry"]
    seeds={}
    for i,side in enumerate("LR"):
        sig=1-2*i
        row,=[r for r in table if r["seed"]=="N16" and r["side"]==side]
        assert row['station']=='低' and float(row['z_F_mm'])==229.
        assert float(row['initial_gamma_deg'])==135. and float(row['width_mm'])==120.
        assert float(row['crank_R_mm'])==24.
        v=lambda k:np.array(json.loads(row[k]))
        fix=maps[side]
        g={k:np.array(fix[k]) for k in ("u","aw","nw","oC","R_native_to_comp")}
        g["rail"]=[(tag,np.array(point),np.array(ax),lo,hi,rr,ri) for tag,point,ax,lo,hi,rr,ri in fix["rail"]]
        g.update(side=side,seed="N16",a=v("crank_axes_math"),o=v("drive_station_midpoints_m"),
                 physical_outward=v("physical_drive_axis"),axis_sign=v("theta_to_physical_sign"),F=v("fixed_F_comp_m"),
                 branch=v("E0_branch"),L=v("L_eye_mm")*1e-3,rho_m=float(row["crank_R_mm"])*1e-3,
                 e=v("output_crank_eye_E0_m")-v("drive_station_midpoints_m"),stock=stock,
                 width_mm=float(row["width_mm"]),h_mm=float(row["normal_offset_mm"]))
        g["center"]=np.mean(g["o"],axis=0)
        g["v"]=np.cross(g["a"],g["e"])
        orig=neutral["actual"][side]
        flat=np.asarray(orig["footplate"]["R_world_from_local"])
        heel=np.asarray(orig["footplate"]["origin_world_m"])
        r,p,yaw=np.deg2rad(neutral["paired_ankle_local_deg"][i])
        assert abs(r)<1e-10 and abs(yaw)<1e-10
        assert np.max(abs(flat-np.asarray(e0["foot_R"])[i]))<1e-12
        g["e0_q"]=np.asarray(e0["feet"][i]["q"])
        assert np.max(abs(g["e0_q"]-[p,sig*r]))<1e-12
        anchor=heel+flat@(.014*(Z-Rx(r)@Z))
        world_cpe=flat@Rx(r)@Ry(p)
        raw_joints=orig["joints_world_m"]
        g["neutral_joints"]={k:world_cpe.T@(np.asarray(point)-anchor) for k,point in
                             dict(raw_joints,O=orig["ball_center_world_m"]).items()}
        assert np.max(abs(np.asarray(raw_joints["E"])-anchor))<1e-7
        e0_eyes=v("plate_eyes_comp_m")
        computed_sole=(Ry(p)@e0_eyes.T-.014*Z[:,None]).T@Rx(-r).T+.014*Z
        model_eyes=np.array([[0.,sig*.03,-.03],[0.,-sig*.03,-.03]])
        assert np.max(abs(computed_sole-model_eyes))<1e-10
        g["sole_points"]=model_eyes
        assert np.max(abs(np.linalg.norm(e0_eyes-g["o"]-g["e"],axis=1)-g["L"]))<1e-10
        assert np.array_equal(np.sign(np.einsum("ij,ij->i",g["v"],e0_eyes-g["o"])),g["branch"])
        assert np.max(abs(np.einsum("ij,ij->i",g["a"],g["physical_outward"])-g["axis_sign"]))<1e-12
        assert abs((g["F"]-g["oC"])@g["R_native_to_comp"][:,2]-.229)<1e-11
        poly,=[x["geometry"]["coordinates"][0][:-1] for x in material if
               x["properties"].get("profile")=="HPT_slot32" and x["properties"].get("physical_leg")==side]
        g["board_poly_m"]=np.array(poly)*.001
        seeds[side]=g
    return dict(design=ddata,rest=rest,anchors=a,seeds=seeds,
                rest_source=dict(points_mm=snap['points_C_D_P_E_W_A_mm'],normal=snap['leg_plane_normal']),
                reference={"F0":f0,"F1":f1},geometry_seed_file=str(design_spec),
                branch_sources=[str(branch_path),str(pose_file)])


