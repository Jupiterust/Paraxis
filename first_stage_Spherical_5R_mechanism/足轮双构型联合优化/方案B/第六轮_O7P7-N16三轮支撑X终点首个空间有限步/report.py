"""Recheck signed evidence without solver work and build the review packet."""
from audit import *

def bfmt(v,d=9):return f"[{v[0]:.{d}f}, {v[1]:.{d}f}]"
def fmt(v,d=6):return "／".join(f"{x:.{d}f}" for x in v)
def generate():
    A=read("A_唯一目标与接触键.json");B=read("B_唯一端点四项改善与滚动.json")
    C=read("C_唯一端点主配载.json");D=read("D_独立配载.json");dgeom=read("D_独立原长度与轮带回代.json")
    e=read("执行账与输入终检.json")
    assert e["used"]==dict(A=0,B=0,C=1,D=1) and e["cumulative"]==12377
    assert A["plan_sha"]==SHA and B["pass_"] and B["arc"]["pass_"] and C["pass_"] and D["pass_"] and dgeom["pass_"]
    assert len(A["proposal_references"])==4 and len(e["returns"])==2
    for row in e["source_files"]:
        p=Path(row["path"]); assert p.stat().st_size==row["bytes"] and h(p.read_bytes())==row["sha256"]
    checks=[]
    with np.load(OUT/"CD_同点力学矩阵.npz") as M:
        for name,x in (("C",C),("D",D)):
            call=x["call"]
            ans=np.load(OUT/call["raw"])["x"]
            assert call["geometry_sha"]==h((OUT/"B_唯一端点四项改善与滚动.json").read_bytes())
            assert call["input_matrix_sha"]==h((OUT/"CD_同点力学矩阵.npz").read_bytes())
            e1=mx(M["A"]@ans-M["b"])
            e2=float(np.max(M["U"]@ans-M["u"],initial=0.))
            e3=float(np.max(np.r_[M["box"][:,0]-ans,ans-M["box"][:,1]],initial=0.))
            tau=-(M["motor"]@ans[:-1]+M["gravity"])
            e4=mx(tau-[r["tau_Nm"] for r in x["legs_axes"]])
            assert e1<1e-5 and max(e2,e3)<1e-7 and e4<1e-6
            assert mx(x["raw_model_witness"]["full_contact"]["grid"])==mx(x["raw_model_witness"]["metrics"]["slot_contact_force"])==0.
            checks.append(dict(pack=name,raw=call["raw"],method=call["method"],solver_residual_eq=e1,
                           solver_residual_ineq=e2,solver_residual_box=e3,torque_raw_readback_Nm=e4))
    out("CD_原向量与门限复核.json",checks)
    outcomes=[
        dict(item="唯一目标端点几何与四项改善",status="通过",scope="K012、原分支与水平脚掌；实体干涉仍沿用代理级别"),
        dict(item="指定K012滚动接续",status="通过原数学模型",scope="原两圆分支、左主动轴朝向由唯一无滑ODE约束；复域系数尾界覆盖全指定实段，无内部采样"),
        dict(item="固定端点三轮准静态",status="通过IPM与DS",scope="两足与WA-L零载，三轮正载，十二轴原名义容量，沿途无独立负载证据"),
        dict(item="连续承载",status="待证",scope="仅起点和唯一端点已有各自配载")]
    tab("四项结论.csv",outcomes)
    labels=["左足整面下降","双足纵向收差","机身 +X 余量恢复","左足 −X 余量恢复"]
    improvements=[dict(metric=labels[i],value_at_0=B["starting_quantities"][i],value_at_target=B["target_quantities"][i],
                 realized_mm=B["improvements_mm"][i],lower_mm=B["conservative_intervals_mm"][i][0],upper_mm=B["conservative_intervals_mm"][i][1])
                 for i in range(4)]
    tab("四项实际改善.csv",improvements)
    assumptions=dict(finished=True,decision=outcomes,solver_used=e["used"],cumulative=e["cumulative"],pose_count=1,s=A["s"],
         lambda_target=.1,mode="K012",improvements=improvements,ratios=B["ratios"],
         contact_load_lower=C["three_wheel_lower_N"],chain_margin_Nm=[C["leg_strict"]["margin_Nm"],C["crank_strict"]["margin_Nm"]],
         body_yaw_positive_remaining_deg=B["window"]["body_Z_positive_margin_deg"],recommended_continue="等待三方审核。任务限定一个目标。",
         source_files=len(e["source_files"]),certificate=1,whole_machine_promotion=0)
    out("联合审核机读.json",assumptions)
    readable(A,B,C,D,dgeom,e,improvements)
    manifest={p.name:dict(bytes=p.stat().st_size,sha256=h(p.read_bytes())) for p in sorted(OUT.iterdir())
              if p.is_file() and p.name!="交付_SHA256.json"}
    out("交付_SHA256.json",manifest)
    print("reviewed",len(manifest),len(e["source_files"]),e["cumulative"])

def readable(A,B,C,D,G,log,m):
    rr="\n".join(f"| {x['metric']} | {x['value_at_0']:.9f} | {x['value_at_target']:.9f} | {x['realized_mm']:.9f} | {x['lower_mm']:.9f} |" for x in m)
    s=B["proof"]; c=B["contacts"];win=B["window"]; r=B["ratios"]
    q="\n".join(f"| {p['key']} | {p['shaft_phase_start']:+.12f} | {p['shaft_angle_delta_rad']:+.12f} | {B['nominal_phases'][p['key']]:+.12f} | {bfmt(p['geometry_bounds_m'])} |"
                for p in c if p["key"]!="WA-L")
    ds=C["float_and_part_residual"]
    doc=f"""# Paraxis O7P7–N16 X_End 首次空间有限步 · 三方审核

**唯一目标 λ=0.100000 通过 K012 端点几何、四项实际改善与两份独立后端静力验收。指定的无滑滚动接续在原数学模型内成立。** 连续承载、沿途全部几何约束与实体干涉仍待证。左足尚有 **{B["target_quantities"][0]:.9f} mm** 净空。

| 交付层级 | 判定 |
|---|---|
| 唯一端点及四项改善 | 原窗口、同支、水平足面及 K012 接触几何通过，四项保守下界均为正 |
| 指定路径上的 K012 滚动 | 原同支、接触法向、纵向滚动及侧向不滑的解析接续成立 |
| 同点静力 | IPM 主配载和 DS 独立复核均通过 |
| 步内连续承载 | 待证，仅有两端各自的静力见证 |

## A　输入与权限

正式执行稿 12,576 字节，SHA-256 为 {SHA}。两位分析 Agent 的同指纹签批与项目负责人在本聊天同一消息中的“我也同意”已关联。读取任务与提案四处上游引用、原分支、物理轮卡、实际足板材料、两份 X_End 原向量及依赖，终检核对 **{len(log["source_files"])} 项**。保留 s=17/1024、原 C1 参考和唯一 K012 键。主轮各保留中心力点与 ±14 mm 轮缘非穿透，右辅轮四带端全部保持接地，左辅轮与两足维持正隙和零力。左辅轮相对自由转子依签批取常量。

有限独立量为机身 X/Z、世界三轴姿态输入和左 CPE 世界投影俯仰。本轮机身实际 X/Z 变化 **{B["motion_world_mm"][0]:+.9f}／{B["motion_world_mm"][2]:+.9f} mm**，世界偏航变化 **{B["motion_world_rotation_rad"][2]:.12f} rad**，左 CPE 投影俯仰变化 **{B["endpoint_secants"]["delta_gamma_rad"]:.12f} rad**。姿态按世界角轴左乘。机身 Y 由右轮的约束恢复，变化 **{B["motion_world_mm"][1]:+.9f} mm**。起点 τ=0 的完整方向缩放差 **{B["tangent"]["diff_scaled"]:.3e}**，同点约束缩放残差 **{B["tangent"]["eq_scaled"]:.3e}**。

[唯一目标、指纹与原接触键](A_唯一目标与接触键.json) · [原始负责人确认关联](A_负责人原始确认关联.json)

## B　唯一端点、误差与运动接续

| 指标 | 起点量 mm | 端点量 mm | 实际改善 mm | 保守正下界 mm |
|---|---:|---:|---:|---:|
{rr}

左足八个材料多边形顶点的实际降幅一致，参考点、最低点和最高点均下降 **{B["material"][0]["highest_point_mm"]:.9f} mm**。右足高度恒定。两板世界 Pitch、Roll 与法向均通过水平核查。足板点高度差是材料局部坐标的仿射函数，使用带槽有效边界顶点覆盖整面。实际收差／实际降足 **{r["rho_actual"]:.9f} mm/mm**，保守区间 **{bfmt(r["rho_interval"])}**，略低于原同点 **{r["one_point_rho"]:.9f}**。合计窗口消耗／实际降足 **{r["eta_actual"]:.9f} mm/mm**，区间 **{bfmt(r["eta_interval"])}**。负值表示净恢复。原 26.188212981 mm/mm 优势维持同点口径。

端点机身旋转对数 Z 正侧消耗 **{win["body_Z_positive_consumed_deg"]:.9f}°**，尚余 **{win["body_Z_positive_margin_deg"]:.9f}°**；八腿轴原 49° 角窗最小留边 **{min(win["motor_margin_deg"]):.6f}°**。两脚 X/Y/Z、机身转姿与 N16 原分支、曲柄、杆、轮架、横桥等代理门槛已在端点核查。横桥／CPE 仍有 **−0.343750 mm** 保守未分离。实体止挡和持续能力待证。

**滚动接续。** WA-R 四点共轴维持接触，右 CPE 轴向固定于原世界方向。右轮侧向约束给出机身 Y，双轮高度锁定右 CPE 俯仰。左主轮转向由唯一侧向无滑初值方程决定。若 u 是左轮航向、χ 为航向角，方程为 χ′=[(O′L)X sinχ−(O′L)Y cosχ]／[(W_L−O_L)·u]。纵向轮心速度是 O′L·u 加相对纵向距离的导数，按真实半径积分并扣除宿主轴向转角。一阶 χ′(0) 为零，有限端点 χ 为 **{s["chi_end_rad"]:+.12e} rad**；保留这一从属量及机身 Y 的有限变化。

左舵角解析初值在数学複变量圆盘上的收缩因子上界 **{s["Picard_contraction"]:.9f}**，原 OC 负根与轮心纵向臂有非零保守界。计算只用起点 Taylor 系数和唯一端点，19 阶后 χ 截断尾界 **{s["chi_Taylor_tail_rad"]:.3e} rad**。冻结起点至目标的源精度另传至 **{s["endpoint_chi_source_error_bound"]:.3e} rad**。名义层的原两圆杆长和 N16 同分支保正，左辅轮沿段间隙严格正，三轮材料点由解析约束满足法向、横向与纵向滚动。解析圆盘仅用于收敛证明，未生成圆盘内物理姿态。各端的源值核对、闭式根标量外包、材料臂长误差及相减容差都在机读数据中登记。

| 轮 | 起相位 rad | 相位增量 rad | 末相位 rad | 端点法向间隙误差包络 m |
|---|---:|---:|---:|---|
{q}

WA-L 端点间隙保守下界 **{c[1]["geometry_bounds_m"][0]:.9f} m**，相对自转增量为零。D 用原上部射线角和闭式前向构造独立恢复杆点，最大世界坐标差 **{G["max_world_point_discrepancy_m"]:.3e} m**，相位回代等效差 **{G["phase_difference_m"]:.3e} m**。

[四项改善和误差](B_唯一端点四项改善与滚动.json) · [四项指标 CSV](四项实际改善.csv) · [原杆长和轮带独立回代](D_独立原长度与轮带回代.json)

## C／D　端点静力、调用与停点

IPM 和双单纯形各解一次固定端点原 K012 力学问题。WM-L／WM-R／WA-R 法向合力保守下界 **{fmt(C["three_wheel_lower_N"])} N**。右辅轮四个原索引放在同一轮约束下，各自仅需非负，轮合力严格正。两脚各 720 格及 WA-L 均为三向零力。最大浮基力／矩残差 **{ds["float_force"]:.3e} N／{ds["float_moment"]:.3e} N·m**。八腿轴最紧 **{C["leg_strict"]["axis"]}**，余量 **{C["leg_strict"]["margin_Nm"]:.6f} N·m**；N16 最紧 **{C["crank_strict"]["axis"]}**，余量 **{C["crank_strict"]["margin_Nm"]:.6f} N·m**。有质量长杆两端反力与同帧四接口按原作用端与世界取矩点随向量归档。

旧脚格后处理首次把轮力误归入末足格，保留诊断。已用原模型物理足格掩码重建和独立复读，两份原向量、输入矩阵、各胎带力和容量结果均原样。重做的是后处理，未重复调用配载。

A／B／C／D 新增求解 **0／0／1／1 次**。仅一个新增物理目标，无额外采样、差分探针或严格区间盒。相同目标的显式复算包括一次启动诊断、首次工作回代和修正后处理时的原目标复核。累计 **12,377／24,000 次**，原冻结模型完整区间证书 **1 项**，整机 **0 晋级**。现停在三方审核，沿途载荷、全段窗口、机械干涉和足底接载待证。

[端点主配载](C_唯一端点主配载.json) · [独立配载](D_独立配载.json) · [十二轴同帧](CD_十二轴角度与力矩.csv) · [接口六维扳手](CD_两结果六维扳手.csv) · [旧脚格误索引诊断](CD_旧脚格索引诊断_保留.json) · [判定矩阵与执行账](执行账与输入终检.json)
"""
    (OUT/"三方审核报告.md").write_text(doc,encoding="utf8")
    (OUT/"复现说明.md").write_text("""# 复现说明

使用原项目 Python 3.12、NumPy、SciPy 与 mpmath。在本目录可以运行 python -X utf8 -B report.py，无需新增求解或姿态即可复查八轴加四轴结果、原矩阵和指纹。完整执行入口为 python -X utf8 -B -X pycache_prefix=./no_cache run.py。已有调用日志会核对原输入及矩阵的指纹，然后直接读取已有原向量，不重复求解。A 与 B 采用冻结数据和起点系数，只恢复一次规定的物理目标。新运行不得改动签批参数、添加飞行模式或覆盖历史项目资料。
""",encoding="utf8")

if __name__=="__main__":
    generate()

