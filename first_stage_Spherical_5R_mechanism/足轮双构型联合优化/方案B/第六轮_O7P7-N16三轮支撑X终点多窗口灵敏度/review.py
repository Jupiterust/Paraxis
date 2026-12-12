"""Prepare the independent C package and the joint-review report."""
from independent import *

def j(name):return json.loads((OUT/name).read_text(encoding="utf8"))
def text_rows(values):return "／".join(f"{x:.6f}" for x in values)

def run():
    r,links,pl,card,Q,X,R,k,spec,prof,stat=preflight()
    A=j("A_原件与同点P回归.json");B=j("B_解析映射及紧约束.json")
    C=j("C_完整形状消元与见证.json")
    log=j("执行账与指纹终检.json")
    force_err=check_archived_coordinate_bounds(X,Q,k,card)
    residual=original_equations(X,k,B,C,None)
    outscope=[]
    for comp in B["legs"]:
        nm=comp["n16"]
        assert min(abs(x) for x in nm["B"])>2e-8 and nm["sigma"]>2e-8
        assert comp["pivots"]["lower"]>0.
        outscope.append(dict(side=comp["side"],n16_diagonal_min_guarded=min(abs(x) for x in nm["B"])-2e-8,
            n16_differential_singular_guarded=nm["sigma"]-2e-8,
            reason="留出 2e−8 m/rad，覆盖曲柄眼位置、舍入及单位向量传播。固定 315.7 mm 杆长和 24 mm 曲柄，局部扰动仅为归档坐标精度。"))
    ranges=C["positive_relation_slope"]
    assert ranges[0]>0 and C["eta_min_outward"][0]>0
    zero=C["z_open_upper_outward"];base=C["z_baseline_outward"]
    assert base[1]<zero[0]<0
    # Cross-sum using the archived finite endpoint and output coordinates.
    qdiff=arr(A["endpoint_window"]["R_End"]["e_feet_mm"])-arr(A["endpoint_window"]["X_End"]["e_feet_mm"])
    bdiff=arr(A["endpoint_window"]["R_End"]["e_body_mm"])-arr(A["endpoint_window"]["X_End"]["e_body_mm"])
    assert maxabs(qdiff[:,0]-bdiff[0])<1e-10 and maxabs(qdiff[:,1:])<1e-10
    assert abs((X["g"]-R["g"]))<1e-10 and abs(X["d"]-R["d"])<1e-10
    assert C["translation_restore"][1]["examples"][0]["feasible"] and C["translation_restore"][1]["examples"][0]["given_p_inside"]
    for row in C["shape_witnesses"].values():
        assert row["a_mm_bound"][0]>0 and row["b_mm_bound"][0]>0 and row["eta_sum_numeric_error"]<1e-10
    r.verify()
    for item in log["sources"]:
        assert digest(Path(item["path"]).read_bytes())==item["actual"]
    independent=dict(full_landmark_bounds=force_err,landmark_error_max_m=max(x["max_error_m"] for s in force_err for x in s.values()),
                    independent_reconstruction=residual,rank_guard_n16=outscope,
                    A_full_precision_s=A["rounding"],cube_axis_and_foot_X_shift_mm=[bdiff[0],qdiff[0,0],qdiff[1,0]],
                    same_reference_shift_difference_mm=maxabs(qdiff[:,0]-bdiff[0]),
                    empty_set_checks=["positive coeff L/K ⇒ eta_S grows strictly with rho",
                        "eta below X requires strict rho below X; equality matches X only",
                        "rho>0 implies eta_S>positive infimum; excludes S'≥0"],
                    no_new_solver=True,no_new_pose=True)
    dump("C_独立原位回代与误差来源.json",independent)
    summary=dict(station="X_End",s=17/1024,full_family_rank=3,quotient_rank=2,m_B_m_L_m_R_mm=[A["endpoint_window"]["X_End"][x] for x in ("m_B_mm","m_L_mm","m_R_mm")],
          S_mm=A["rounding"]["actual_sum"],questions=C["questions"],ratio_X=C["etaX"],rho_X=C["rhoX"],eta_min=C["eta_min"],
          recommendation=[],conditional_witness="半收差示例用于解释取舍，待联合审核设定最低可接受收差率后再决定是否送签。",
          used=log["used"],new_poses=0,solver_count=0,cumulative=12375,certificate=1,whole_machine_promotion=0)
    dump("联合审核机读.json",summary)
    report(A,B,C,log,stat,independent)
    manifest={p.name:dict(bytes=p.stat().st_size,sha256=digest(p.read_bytes())) for p in sorted(OUT.iterdir())
              if p.is_file() and p.name!="交付_SHA256.json"}
    dump("交付_SHA256.json",manifest)
    print(len(manifest),len(r.actual),summary["S_mm"],summary["eta_min"])

def report(A,B,C,log,stat,independent):
    qrows="\n".join(f"| {a['route']} | {text_rows(a['v'])} | {a['g_down_mm']:.6f} | {a['d_decrease_mm']:.6f} | {a['X_per_g']:.6f} | {a['limiting_linear_row']['key']} | {a['occurred_finite']} |" for a in A["Q_recovered"])
    E=A["endpoint_window"]["X_End"];R=A["endpoint_window"]["R_End"]
    x=C["shape_witnesses"]["X_End基线"];half=C["shape_witnesses"]["半收差示例"]
    rows=[]
    for label,b in (("Q 同点 X 预测",C["baselines"]["q_only_predicted"]),("Q→X_End 有限段平均",C["baselines"]["Q_to_X_End_average"]),
                    ("X_End 同点 X",x),("X_End 半收差示例",half)):
        rows.append(f"| {label} | {b['eta_B']:.6f} | {b['eta_L']:.6f} | {b['eta_S']:.6f} | {b['rho']:.6f} |")
    coef=C["coeff"];pz=C["translation_restore"][1]["examples"][0];bx=C["translation_restore"][0]["examples"][0]
    ss=C["eta_min"];s_guard=C["eta_min_outward"]
    left,right=B["legs"]
    doc=f"""# Paraxis O7P7–N16 X 终点多窗口灵敏度与平面局部能力 · 三方审核

**在 X_End 的原三轮平面族内，降低机身 +X、左足 −X 两项窗口的合计消耗，需要接受较低的收差效率。** 若收差率至少维持 X 基线，严格降低合计消耗的方向为空集。继续降足且收差时，两项窗口合计余量的一阶变化必为负。本轮给出完整的局部取舍关系及一个可复算示例，有限步推荐 **0 条**。

## A　签批核验、Q 点排程及窗口恒等式

签批原稿 9,576 字节，SHA-256 为 {FINGERPRINT}。项目负责人在本聊天确认执行，两位分析 Agent 已分别签批。核对正式任务书 7 处引用、提案 5 处引用、上轮 47 项清单和实际传递依赖，共 **{len(log["sources"])} 项**。上轮清单及非签批文档保留现场登记的指纹。上游文件均保持原样。Q 点用于回顾排程，R_End 用于窗口恒等式复核，唯一新分析点为归档 X_End。

| Q 方向 | X、Z、β（mm、mm、rad） | 降足率 mm | 收差率 mm | 前移／降足 mm/mm | 线性限制 | 有限步 |
|---|---|---:|---:|---:|---|---|
{qrows}

P 的收差率为 R 的一半，两足 X 偏差均值的一阶变化为零。P 的分母区间严格为正，预测前移／降足介于 X 和 R 之间，在两个原名额中保持同点对照。P 未试有限步。

| 原定姿 | 机身 +X 留边 mm | 左足 −X 留边 mm | 右足 +X 留边 mm | 两指定项合计 S mm |
|---|---:|---:|---:|---:|
| R_End | {R["m_B_mm"]:.9f} | {R["m_L_mm"]:.9f} | {R["m_R_mm"]:.9f} | {R["S_mm"]:.12f} |
| X_End | {E["m_B_mm"]:.9f} | {E["m_L_mm"]:.9f} | {E["m_R_mm"]:.9f} | {E["S_mm"]:.12f} |

S=40+eL−eB。纯共同 X 平移给机身 +X 和左足 −X 留边相反的变化量，g、d 和 S 的导数严格为零。R_End 至 X_End 两足与机身的世界 X 变化一致，按原轮轴 −Y 的相位率与无滑约束相容。任务书所列 4.457523 mm 与分别圆整两项再相加一致。全精度相加为约 **4.457523504935 mm**，合计直接圆整六位为 **4.457524 mm**。这处显示差额不影响恒等式及排序。正的合计不能替代任一单项余量。

[来源与全精度回归](A_原件与同点P回归.json) · [Q 方向表](A_Q方向及P排程.csv)

## B　X_End 解析方向全集

固定原 C1 s=17/1024，机身方向和 Y、水平足板方向、踝 Yaw 及原装配分支保持冻结。双主轮固定轮心高度，右辅轮与右主轮的高度差给出右 CPE 角率为零。左辅轮有正隙，其自转为未指定自由相位，与窗口无关。每条 OC 负根主元、OD／DP 两圆长度行与 N16 两个曲柄圆主元均远离零。左右腿缩放平面闭环的最小奇异值保守下界分别 **{left["pivots"]["lower"]:.8f}／{right["pivots"]["lower"]:.8f}**。三轮相位从各材料点无滑关系决定，右 CPE 角率主元绝对下界 **{B["right_beta_contact_pivot_abs_lower_m"]:.6f} m**。消元后可自由指定世界 X、Z、物理左 CPE 绕 +Y 的角率，反读这三项给恒等子式。因此该平面族的形状和位移切向秩为 3，去掉共同 X 平移后为 2。

令 p、z、β 分别为世界机身 X、Z 的 mm 率和物理左 CPE 的 rad 率。在归档水平全板上，同侧所有有效材料最低点并列且同速。X_End 的有符号相对 X 差为正，给出一张平面片。记 A={coef["A"]:.9f}、f={coef["f"]:.9f}、kL={coef["L"]:.9f}、K=kR−kL={coef["K"]:.9f}。

- 降足率 a=Aβ；收差率 b=fβ−Kz；S′=kLz+fβ。
- 严格降足的正射线统一按 a=1 归一化，β=1/A。全集为 z∈(−∞, {C["z_open_upper"]:.9f})，开端是 b=0。β=0 单列为退化边界，z<0 可收差但降足为零，效率比值无定义。
- ρ=b/a，ηS=η下确界+(kL/K)ρ。η下确界约 **{ss:.9f} mm/mm**，数值外包 **[{s_guard[0]:.9f}, {s_guard[1]:.9f}]**。该值对应 ρ=0 的开边界，严格收差集合只能逼近。
- 同尺度降低 ηS 的区间为 **0<ρ<{C["rhoX"]:.9f}**。写成 z 约为 **({C["z_baseline"]:.9f}, {C["z_open_upper"]:.9f})**。有向误差传播后的保证区间 **({C["questions"][0]["conservative_inner"][0]:.9f}, {C["questions"][0]["conservative_inner"][1]:.9f})**。两端细带按机器数据标记为数值未定级。
- 若 ρ≥X 基线，则 z≤zX，和严格降低 ηS 所需的 z>zX 矛盾。边界 z=zX 时两指标均与基线相等。S′≥0 要求 z>0，而严格降足且收差要求 z<z0<0。这两项空集由同一仿射关系的正系数确定。

| 口径 | 机身 ηB | 左足 ηL | 合计 ηS | 收差／降足 ρ |
|---|---:|---:|---:|---:|
{chr(10).join(rows)}

[全窗口有符号灵敏度](B_全窗口有符号灵敏度.csv) · [原方程、单位与矩阵](B_解析映射及紧约束.json) · [完整形状消元](C_完整形状消元与见证.json)

## C　恢复共同平移、独立回代与决策

归一化后 ηB=p、ηL=ηS−p。X_End 两足和机身的位置窗口均处于内点，故本平面族的同点切向不对 p 设有限上下界。各正负侧余量以及相应 B 系数逐窗保存。对任意给定线性尺度 ℓ>0，把所有 B=+1 行的 p 下界、B=−1 行的 p 上界及 B=0 行的常数条件取交集。此口径只预测该尺度的线性可行性。

半收差示例采用 (p,z,β)=**({half["input"][0]:.9f}, {half["input"][1]:.9f}, {half["input"][2]:.12f})**，按两条窗口的剩余量比例恢复平移。a 的保守下界 **{half["a_mm_bound"][0]:.9f}**，b 的保守下界 **{half["b_mm_bound"][0]:.9f}**。取线性尺度 ℓ=0.1，保守 p 交集为 **[{pz["compatible_p_mm_per_unit"][0]:.6f}, {pz["compatible_p_mm_per_unit"][1]:.6f}]**，左右界分别由 **{pz["low_controller"]}** 和 **{pz["upper_controller"]}** 决定，示例 p 在区间内。X 基线同一尺度的 p 交集为 **[{bx["compatible_p_mm_per_unit"][0]:.6f}, {bx["compatible_p_mm_per_unit"][1]:.6f}]**，其原 p 不在内。这是数学窗口预测，未生成姿态。保守包络、实际止挡和载荷变化率维持逐点或待证口径。

独立采用原长度方程、完整材料点速度、轮心到轮带力臂和 N16 曲柄虚位移回代。最大归一方程残差 **{max(r["scaled_equation_residual_max"] for r in independent["independent_reconstruction"]):.3e}**。利用上轮 Q 输入、X_End 原进度和原符号根有向重建，归档坐标传播上界 **{independent["landmark_error_max_m"]:.3e} m**，比分析采用的 1 nm 保护量小。计算结果覆盖名义冻结模型。

既有 X_End 两份同点载荷向量均复核。三保留轮的法向力下界为 **{text_rows(stat[0]["wheel_lower_N"])} N**，腿轴和 N16 最小名义力矩余量为 **{stat[0]["min_leg_Nm"]:.6f}／{stat[0]["min_crank_Nm"]:.6f} N·m**。WA-L 与双足的原载荷为零。上述载荷只适用于原 X_End，未外推。横桥／CPE −0.343750 mm 保守包络未分离，实体、连续窗口、步内静力及足底接载继续待证。

本轮不给出单一有限步推荐。严格降低 ηS 的方向组成连续取舍区间，ηS 越低则 ρ 越低。后续可先确定最低可接受的 ρ，再在原物理窗口中讨论相应方向。半收差示例用于复核这项取舍。

**ABC 新增求解 0／0／0 次，新增姿态、几何试点、配载和严格区间盒均为 0。** 累计 **12,375／24,000 次**，原冻结模型完整区间证书 **1 项**，整机 **0 晋级**。停在三方联合审核。

[独立原位回代](C_独立原位回代与误差来源.json) · [既有静力回读](C_X_End归档静力回读.json) · [执行账与原件终检](执行账与指纹终检.json)
"""
    (OUT/"三方审核报告.md").write_text(doc,encoding="utf8")
    (OUT/"复现.md").write_text("""# 复现说明

在本目录使用原项目 Python 3.12、NumPy、SciPy 和 mpmath。以 UTF-8 及禁止缓存启动 study.py，依次执行 A、B 同点解析。再同样启动 review.py，从已冻结的源量和已写出的同点矩阵独立复核 C 包并编制报告。两个入口不导入旧研究执行脚本，不调用求根、配载、优化或几何试点。执行账和输入指纹保留完整路径及来源。
""",encoding="utf8")

if __name__=="__main__":
    run()

