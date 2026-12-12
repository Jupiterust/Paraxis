"""A gate, B efficiency proofs, C independent same-point check."""
from space import *

def source_rows(X,k,up,contacts,edge):
    rows=[]
    def rec(id,kind,src,field,applies,formula,decision,frame="world X forward, Y left/right, Z up"):
        rows.append(dict(id=id,class_=kind,file=src,field=field,applies=applies,formula=formula,
                         decision=decision,frame=frame))
    rec("F1","授权硬条件",up,"第 III 节搜索域：实际足体保持水平","左右 S 与有效材料面",
        "ωS,x=ωS,y=0；水平两足保留各自世界偏航坐标","保持。属于本任务继承的轮式共触规则；非踝的机械自由度限制")
    rec("F2","机械硬条件",ROOT/"paraxis_stage_b_ankle.py","axes_and_offset，XYZ，offset_m=.014","左右踝 CPE—Pitch—I—Roll—S",
        "ω_CPE=ωS+dot roll eX+dot pitch eY；原 XYZ 相对 Yaw 率 0；vS=vE−.014 dot roll eY",
        "各轴用当前物理作用端。相对 Yaw 锁定与世界姿态区分")
    rec("G1","机械硬条件",ROOT/"paraxis_contact_model.py","vectors、leg_geometry、spherical","左右 O–C–P–D 闭链，CPE直杆",
        "闭链长度导数＋平面法向导数，OC/OD两射线及原符号支","保持")
    rec("G2","机械硬条件",I/"n16_model.py","foot_chart、14mm原N16配置","每侧两条定长杆和物理外向曲柄轴",
        "B·dotθ=A·[dot Pitch,dot mirrored Roll]；同支分子/分母与读角符号","保持")
    rec("T1","接触原口径",III/"phase3.py","all_wheels；WM 变倾时取 ±14 mm 低缘；WA 签批固定两胎带端点",
        "WM-L、WM-R、WA-R、WA-L","v(P)=v(W)+(ω_CPE+spin·axis)×(P−W)；同轮共相位、自由轴；正隙不加等式",
        "原机制与理想无滑；WA-L相位自由")
    rec("P1","历史平面参数化",MOVE/"nodes.py","b_geometry、body平移 X/Z、同右 CPE、同水平轴",
        "机身世界 Y 与三个转姿，两个 CPE 的跨平面方向","历史固定机身姿态及横移；空间比较解除这些附加钉住量",
        "机身转姿可作为浮基变化；右CPE姿态与零侧移需由三轮接触重验")
    rec("K1","窗口",PLAN/"B_全窗口有符号灵敏度.csv","各符号余量、轴窗与正间隙",
        "机身、足参考点与原关节","位置±20 mm、转姿±3°、腿轴49°、theta ±10°；实体N16止挡未证",
        "严格内点只记录消耗。空间代理和后续载荷不作为凭空新增模型限制")
    for p in contacts:
        rec(p["wheel"]+f'.{p["index"]}',"材料点",MOVE/"X_End_B几何.json","wheels/contact_xyz_m；成对原力向量",
           p["physical_side"]+" "+str(p["point_m"]),f'gap={p["normal_residual_m"]:.8g} m, axial={p["axial_coordinate_m"]:.4f} m; N={p["nominal_load_N"]}',
           ("正载零隙，三速度等式" if p["positive"] else ("零隙零载，列保持与可分离分支；G≥0"
               if p["held_default"] else "正隙零载，瞬时无接触活动行")))
    for j,p in enumerate(edge):
        rec(f"rim{j+1}","几何单边",III/"phase3.py","all_wheels 横倾低缘规则",p["wheel"]+" "+str(p["point_m"]),
            "dot gap≥0，结合正载中点无抬升，两端对称合并为零camber",
            "不新增支点、无额外反力")
    rec("U1","适用范围",up,"第III节＋原签批的实体边界","假设倾斜、全部三维实体与其他载荷模式",
        "若另案允许倾斜，重新建最低材料点分片与授权；本轮保持水平",
        "倾斜和新接触组合在签批比较域之外")
    return rows

def Qread(previousA,prevC,X):
    M=previousA["endpoint_window"]["X_End"]
    p=a(X["body"])[[0,1,5]]
    ref=a(M["ref_body"])[[0,1,5]]
    pts=a(X["foot"]);refs=a(M["ref_feet"])
    eb=1000*(p-ref);ef=1000*(pts-refs)
    facts=dict(body_reference_m=ref,sole_reference_m=refs,body_offset_mm=eb,sole_offset_mm=ef,
       m_B=20-eb[0],m_L=20+ef[0,0],m_R=20-ef[1,0],d=abs(ef[1,0]-ef[0,0]),g=X["foot_gaps_mm"][0])
    assert mx(a([facts["m_B"],facts["m_L"],facts["m_R"]])-[M["m_B_mm"],M["m_L_mm"],M["m_R_mm"]])<1e-11
    assert abs(facts["g"]-11.241359245480698)<1e-10 and facts["d"]>0
    return facts

def a_gate(legs,B,oracles,modes,X,k,prevB,prevC):
    # Translate the previous plane columns onto the same space matrix.
    shell=np.eye(24)[[1,3,4,5]]
    plane_basis=np.c_[B[:,:3],B[:,6]]
    prior=a(prevB["full_24"])
    matrix_difference=mx((plane_basis[:,:3]-prior)/COL_SCALE[:,None])
    assert matrix_difference<=1e-8
    checklist=[]
    for q in modes:
        J=np.vstack((q["equivalent_J"],shell))
        r=a(q["row_scale"])
        report=report_rank(J,np.r_[r,.1,1.,1.,1.],plane_basis,20)
        checklist.append(dict(mode=q["id"],rank=report,prior_plane_scaled_difference=matrix_difference,
             regular_3_columns_and_air_spin=True))
    mat=a([leg["sole"]@B*1000 for leg in legs])
    saw=np.stack((mat[0,2],mat[1,0]-mat[0,0],mat[0,0]-1000*B[0]))
    stored=a([prevB["ground_gap_mm_rate"],prevB["relative_d_mm_rate"],prevB["S_rate_mm"]])
    assert mx(saw[:,:3]-stored)<1e-9
    assert mx(saw[:,0])<1e-12
    aa=-saw[0,2];K=saw[1,1];L=saw[2,1];f=saw[2,2]
    c0=-(f/aa)*(1+L/K);c1=L/K
    for x,lims in ((c0,prevC["eta_min_outward"]),(c1,prevC["positive_relation_slope"])):
        assert lims[0]<x<lims[1]
    x=a(prevC["shape_witnesses"]["X_End基线"]["input"])
    p0=-saw[:,0:3]@x
    assert abs(p0[0]-1)<1e-10 and abs(p0[1]-prevC["rhoX"])<1e-9 and abs(p0[2]-prevC["etaX"])<1e-9
    for L0,O in zip(legs,oracles):
        for key,v in O.items():assert mx(L0["points"][key]@B-v)<1e-10,(key,L0["side"])
        assert mx(L0["ankle_angle"]@B)<1e-10
    result=dict(pass_=True,basis=B,parameter_units=["mm","mm","rad","rad","rad","rad","rad"],parameters=PARAMETERS,
       projection="轮心/支链原始运动可独立恢复 Q 输入；p,z,β和三个世界机身角率由速度直接读回、WA-L自转独立",
       rank_shape=dict(raw_zero_dim=7,air_free_spin_dim=1,configuration_dim=6,
          common_world_X_dim=1,effective_shape_quotient=5,dropped_world_body_pitch_by_objectives_only=1,
          planar_dim_with_air=4,planar_configuration_dim=3,planar_shape_dim=2,
          note="机身纯世界Pitch不改髋心位置，但改变姿态窗及上部关节。目标函数的隐核不会删去这项窗口代价。"),
       chart_dependency_proof=[
          "主轮两侧几何法向不等式分别为中点法向±0.014*camber；中点正载法向固定，使左右CPE各camber=0。无虚构载荷点。",
          "右主轮与原正载右辅轮点的中心矢量除轴向项外具有不同X，法向率差钉住右CPE pitch。两侧向行之差为右CPE yaw ×ΔX，故右CPE yaw=0。",
          "右轴方向不动、右轮侧滑为零以及 O/C/D 同平面推出世界机身 Y 率为0。左主轮侧滑条件等价左 CPE yaw ×(W_L−O_L)_X=0，左 yaw 也固定。",
          "两个OC负根的X主元与OD/DP长度矩阵都非零。左右髋心速度由基座世界扭量给定，左CPE pitch保留；N16曲柄率由单支链轴向闭式被动传播。保留轮各自滚动方程唯一给相位率。",
          "右辅轮三个零载端点的法向与全部材料速度在此核均为零。任何可开放集合的单边锥缩成同一线性空间。存在严格一阶分离的分片为空，可能高阶离开仍待证。"],
       pivots=dict(right_wheel_longitudinal_separation_m=legs[1]["p"]["A"][0]-legs[1]["p"]["W"][0],
          left_hip_to_mainwheel_X_m=legs[0]["p"]["W"][0]-legs[0]["p"]["O"][0],
          negative_C_x_m=[(leg["p"]["C"]-leg["p"]["O"])[0] for leg in legs],
          D_circle_determinant_m2=[np.linalg.det(a([(lg["p"]["D"]-lg["p"]["O"])[[0,2]],(lg["p"]["P"]-lg["p"]["D"])[[0,2]]])) for lg in legs]),
       planar_check=checklist,fully_physical_cols=COLUMNS,plane_added_rows=["body_Y","omega_X","omega_Y","omega_Z"],
       scaled_plane_map_largest_diff=matrix_difference,plane_sole_and_gap_rates_max_diff=mx(saw[:,:3]-stored),
       objective_rows_g_d_S_mm=saw,c0=c0,c1=c1,plane_match_X=dict(a=p0[0],rho=p0[1],eta=p0[2]),rank_open=True)
    return result

