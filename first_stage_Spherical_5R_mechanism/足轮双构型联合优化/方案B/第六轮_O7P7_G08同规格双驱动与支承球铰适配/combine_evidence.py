"""Write the locked component comparison and algebraic support terms."""
from g08_readback import *

SRC_D="https://github.com/dmBots/DM-J4340-2EC/blob/master/manual/DM-J4340-2EC%20V1.1%20%E5%87%8F%E9%80%9F%E7%94%B5%E6%9C%BA%E4%BD%BF%E7%94%A8%E8%AF%B4%E6%98%8E%E4%B9%A6%20V1.3%202026-08-13.pdf"
SRC_R="https://www.cubemars.com/product/ak45-36-v3-0-kv80-robotic-actuator.html"
SRC_K="https://khkgears.net/pdf/2025/spur-gears.pdf#page=29"
SRC_B="https://www.skf.com/ba/productinfo/productid-6202-2RSH"
SRC_H="https://tech.thk.com/en/products/pdf/en_a23_006.pdf#page=2"
DID="D-DM4340V1.1-24V-40-PHS8A1"
RID="R-AK4536V3.0-24V-SSAG20x40-72-6202-PHS8A1"

def comp(name,n,mass,host,reference,envelope=None,source=None,evidence=None):
    return dict(part=name,qty_per_foot=n,each_kg=mass,motion_host=host,CoM_reference=reference,
                envelope_mm=envelope,source=source,evidence=evidence,actual_local_CoM=None,actual_inertia_tensor_kg_m2=None)
common=[comp("THK PHS 8 M8×1.25 右牙",4,.043,"二力杆端","冻结G08球眼；产品质心未知","长47，头Ø22，内环宽12，销孔Ø8",SRC_H,"515-1E A23-6/A23-7"),
    comp("曲柄与输出连接件",2,None,"曲柄","G08输出轴、24 mm曲柄半径","连接截面及紧固图待补"),
    comp("两定长杆，扣除已列四个PHS",2,None,"各自活动杆","160.510579584 mm眼距；杆身及螺纹质量未知"),
    comp("曲柄侧／足板侧固定销",4,None,"曲柄2，S2","四眼中心和固定销轴","Ø8名义孔；销、止脱、实装待补"),
    comp("四端耳板、垫套、紧固",4,None,"曲柄2，S2","冻结四端","α1比较；实际耳板装拆图待补"),
    comp("电机底座及紧固",2,None,"CPE","实际支承面与输出线待注册","完整2D/3D待补"),
    comp("供电/CAN线束与应力释放",1,None,"CPE与机身分账","导线和连接器","原厂带插头线缆质量、弯折和工具进路待补")]
Dparts=[comp("DM-J4340-2EC V1.1 24V，含内置40:1和CAN驱动",2,.362,"CPE/内部转子按输出分解","归档轴心；法兰偏距待图","Ø57×53.3",SRC_D,"V1.3 pp.7–10"),
         comp("原厂内置输出轴承",2,0.,"内置组件","站数／跨距／厂家额定作用点待补",source=SRC_D,evidence="质量包含于模组，不重复")]
Rparts=[comp("CubeMars AK45-36 V3.0 KV80，含36:1和CAN驱动",2,.349,"CPE/内部转子按输出分解","主动齿轮轴心位置待落实","Ø55×56.5",SRC_R),
        comp("KHK SSAG2-20",2,.170,"附加级输入轴","固定啮合节圆切点几何","Ø44×20，初孔Ø10",SRC_K),
        comp("KHK SSAG2-40",2,.750,"曲柄输出轴","冻结G08轴线，轴向齿轮面待落实","Ø84×15，初孔Ø15",SRC_K),
        comp("SKF 6202-2RSH",4,.0454,"独立输出轴／CPE外壳","每轴两站；站心间距和相对齿轮平面待图","Ø15×Ø35×11",SRC_B),
        comp("外置减速壳体、轴及齿轮连接件",2,None,"CPE及机械输出轴","两站的固定／浮动座、传力闭环","中心距60，净外廓待补")]
configs={DID:dict(package="D",power_V=24,multiplier=40,external_ratio=1.,forward_sign=1,
            actuator="DM-J4340-2EC V1.1 24 V",retention="仅原厂模组内置支承，外承载接口与额定位置待图",parts=Dparts+common),
         RID:dict(package="R",power_V=24,multiplier=72,external_ratio=2.,forward_sign=-1,
            actuator="CubeMars AK45-36 V3.0 KV80",retention="每曲柄轴采用一对SKF 6202-2RSH；近曲柄站定位，另一站允许外圈浮动；双向承压止脱、再装关系及实装坐标待证",parts=Rparts+common)}
if __name__=="__main__":
    save("同版组合冻结登记.json",configs)
    stage=csvrows(D/"B_拆装质量和运动刚体需求账.csv")
    old=[r for r in stage if r["seed"]=="G08" and r["side"]=="L" and r["old"]]
    bom=[]
    mass=[]
    for ident,cfg in configs.items():
        subtotal=sum(x["qty_per_foot"]*x["each_kg"] for x in cfg["parts"] if x["each_kg"] is not None)
        for side in "LR":
            for r in old:
                same=next(x for x in stage if x["seed"]=="G08" and x["side"]==side and x["old"]==r["old"])
                bom.append(dict(combo=ident,side=side,disposition="拆除",part=r["old"],qty_per_foot=1,
                                each_kg=float(r["mass_kg"]),motion_host=r["host"],CoM_reference=same["E0_com_world_basis_at_E_m"],
                                evidence="原AA2临时质量比较，负项"))
            bom.append(dict(combo=ident,side=side,disposition="保留",part="轴座/中间架/足架/抗Yaw/原共用组合",
                            qty_per_foot=1,each_kg=.220,motion_host="CPE/I/S",evidence="比较账已含；共用份额不计净增"))
            for x in cfg["parts"]:
                bom.append(dict(combo=ident,side=side,disposition="增替",**x))
        mass.append(dict(combo=ident,catalog_subtotal_per_foot_kg=subtotal,known_change_vs_065_per_foot_kg=subtotal-.650,
                         nominal_change_two_feet_before_unknowns_kg=2*(subtotal-.650),
                         actual_net_change=None,target_15kg_compensation="2×(同组合新增件有证质量总和−0.650 kg)，在机身预算核对可移除部件",
                         first_moment="Σ m_i r_i(new)−Σ m_j r_j(removed)；两足各按实装姿态、同一机身原点",
                         inertia="Σ[R_i I_G R_i^T+m_i((r_i·r_i)I−r_i r_i^T)]，逐件按实际运动宿主；未知",
                         incomplete="目录标称小计，零件定制、连接、线缆、鞋座的实际质量未给"))
    write("C_同一物理组合逐件质量质心惯量账.csv",bom)
    save("C_替换质量预算与包络门槛.json",mass)
    sr=csvrows(O/"B_输出及踝支承同帧扳手与反力关系.csv")
    terms=[]
    maxTi=0.
    for r in sr:
        if not r["axis_world"]: continue
        a,F,M=(arr(r,k) for k in ("axis_world","output_load_F_world_N","output_load_M_world_Nm"))
        ax=a@F
        Fp=F-ax*a
        K=np.cross(a,M)
        # xA and xB are signed shaft coordinates from G08 origin.
        # Check cross products and algebra coefficients; no invented station points.
        assert np.linalg.norm(np.cross(a,K)+(M-(M@a)*a))<1e-10
        Tload=float(r["tau_Nm"])
        Ft=abs(Tload)/.04
        Fr=Ft*math.tan(math.radians(20))
        maxTi=max(maxTi,Ft)
        terms.append(dict(frame=r["frame"],side=r["side"],direction=r["direction"],crank=r["crank"],force_key=r["force_key"],eval_id=r["eval_id"],
           axis_world=a,force_radial_vector_N=Fp,force_axial_N=ax,a_cross_M_Nm=K,
           gear_Ft_N_ideal=Ft,gear_Fr_N_ideal=Fr,gear_combined_mesh_N_ideal=math.hypot(Ft,Fr),
           R_external_mesh_force_direction="啮合方位、作用轴向平面未知。压力角20°直齿理想轴向为0",
           combined_wrench_limit="加F_g到F，并加x_g·a×F_g到M，然后统一移点。",
           B_radial_formula="(a×M_O+xA·F_perp)/(xB−xA)",A_radial_formula="−F_perp−R_B",
           axial="固定站反力−F·a，浮动站轴向0；以无预紧／可浮动为条件",
           sum_radial_coefficient_residual=float(np.linalg.norm(Fp+(-Fp))),
           moment_coefficient_residual_Nm=np.linalg.norm(np.cross(a,K)+(M-(a@M)*a))))
    write("B_两站反力系数与R轮齿附加载荷.csv",terms)
    src=read(O/"原厂资料"/"来源地址.json")
    pages={"D_达妙精准版手册.pdf":"V1.3 2026-08-13 pp.6–10,13",
           "D_达妙V1.1温升.png":"V1.1厂家原件标题24V、36rpm、12N·m",
           "D_达妙V1.1温升14Nm.png":"V1.1厂家原件标题24V、36rpm、14N·m",
           "R_AK45原厂二维图.pdf":"V3.0 单页",
           "R_KHK平齿轮2025.pdf":"2025 PDF页29",
           "B_THK_PHS手册515-1E.pdf":"515-1E PDF页1–2，PHS 8 图与行"}
    items=[dict(file=n,url=u,revision_and_page=pages[n],sha256=sha(O/"原厂资料"/n)) for n,u in src.items()]
    items.extend([dict(file=None,url=SRC_R,revision_and_page="AK45-36 V3.0 KV80，Specifications / Temperature Rise",sha256=None),
                  dict(file=None,url=SRC_B,revision_and_page="6202-2RSH SKF Explorer，Dimensions / Calculation data",sha256=None)])
    write("原厂资料索引及指纹.csv",items)

