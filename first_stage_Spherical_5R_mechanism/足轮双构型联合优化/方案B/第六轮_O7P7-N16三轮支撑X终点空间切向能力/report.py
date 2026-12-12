"""Build the read-only audit deliverables from the saved A, B and C outputs."""
from audit import *
from mpmath import iv
iv.dps=55

def get(n):return json.loads((OUT/n).read_text(encoding="utf8"))
def fmt(x,d=6):return "／".join(f"{v:.{d}f}" for v in x)
def bfmt(q,d=9):return f"[{q[0]:.{d}f}, {q[1]:.{d}f}]"

def pivot_bounds(A):
    def ip(x):return iv.mpf(float(x))+iv.mpf([-1e-9,1e-9])
    def bnd(x):return [np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)]
    result=[]
    for v in A["model"]:
        P=v["p"]
        C=[ip(x)-ip(y) for x,y in zip(P["C"],P["O"])]
        D=[ip(x)-ip(y) for x,y in zip(P["D"],P["O"])]
        L=[ip(x)-ip(y) for x,y in zip(P["P"],P["D"])]
        w=ip(P["A"][0])-ip(P["W"][0]) if v["side"]=="R" else ip(P["W"][0])-ip(P["O"][0])
        vals=[bnd(q) for q in [C[0],D[0]*L[2]-D[2]*L[0],w]]
        assert all(x[0]*x[1]>0 for x in vals)
        assert min(abs(b) for b in v["N16"]["B"])-2e-8>.02
        result.append(dict(side=v["side"],signed_OC_x_m=vals[0],OD_DP_pivot_m2=vals[1],no_side_slip_X_lever_m=vals[2],
                        N16_B_m_per_rad_abs_lower=min(abs(x) for x in v["N16"]["B"])-2e-8))
    return result

def review():
    A=get("A_空间矩阵秩与平面回归.json"); B=get("B_空间方向与效率证据.json")
    C=get("C_原方程独立复核.json"); F=get("A_原件指纹与执行授权.json"); L=get("执行账与指纹终检.json")
    for q in L["source_files"]:
        p=Path(q["path"])
        assert p.stat().st_size==q["bytes"] and h(p.read_bytes())==q["sha256"]
    assert A["pass_"] and A["scaled_plane_map_largest_diff"]<1e-8 and len(F["task_references"])==7
    assert len(A["named_branches"])==8 and all(q["null_dimension"]==7 and q["strictly_open_WA_R_point_count"]==0 for q in A["named_branches"])
    assert len(B["comparisons"])==4 and len(C["kinematic_rows"])==4
    assert all(L[key]==0 for key in ("A_calls","B_calls","C_calls","new_poses","finite_steps","difference_probes","strict_interval_boxes"))
    pb=pivot_bounds(A);out("A_结构秩主元保守界.json",pb)
    with (OUT/"B_逐窗有符号代价.csv").open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    chosen="等收差且净恢复"
    early=min((float(q[chosen+"_linear_at_mprime_negative"]),q["part"],q["window"])
              for q in rows if q[chosen+"_linear_at_mprime_negative"])
    E=B["comparisons"][chosen]; robust=B["comparisons"]["高收差且净恢复"]; z=B["comparisons"]["等收差零消耗"]
    out("联合审核机读.json",dict(status="三方审核",choice=chosen,current="同点一阶见证，有限步另审",
         accepted_branches=[m["id"] for m in A["named_branches"]],archive="X_End",s=17/1024,
         sources=len(L["source_files"]),plane_space_rank=[20,17],planar_shape_rank=2,spatial_shape_after_quotient_rank=5,
         rho=E["rho"],eta_plane=A["plane_match_X"]["eta"],eta_space=E["etaS"],
         same_rho_residual=E["E_same_rho"],combined_restore=E["S_derivative_bound"],leg_and_ankle_rates_deg=E["first_12_output_rate_deg"],
         closest_linear_quantified_window=early,robust_above_rho_excess=robust["X_rho_excess"],
         passes_three_claims=True,static_only_archive=True,solver_count=0,new_poses=0,certificate=1,cumulative=12375,whole_machine_promotion=0))
    Q=A["base_windows"]; loads=B["source_load"]; proof=B["proof"]
    rr="\n".join(f"| {tag} | {d['rho']:.9f} | {d['etaS']:+.9f} | {bfmt(d['E_same_rho'])} | {d['S_derivative']:+.9f} |" for tag,d in B["comparisons"].items())
    rk="\n".join(f"| {m['id']} | {m['zero_WA_R_points_held_list']} | {m['rank']['row_count']} | {m['raw_J_numeric_rank']} | 17 | 7 |" for m in A["named_branches"])
    dd="／".join(x["side"]+bfmt(x["OD_DP_pivot_m2"]) for x in pb)
    maxerr=max(abs(r["E_by_world_velocity"]-r["E_by_roll_yaw_algebra"]) for r in C["kinematic_rows"])
    doc=f"""# Paraxis O7P7–N16 X_End 空间切向能力与原平面对照 · 三方审核

**X_End 的原三轮空间速度允许在维持 X 基线收差率时整面降足，并恢复机身 +X 与左足 −X 两项余量。** 归一化为左足每单位进度下降 1 mm，收差保持 **{E["rho"]:.9f} mm/mm** 时，原平面两项合计消耗 **{A["plane_match_X"]["eta"]:.9f} mm/mm**，空间见证合计恢复 **{E["S_derivative"]:.9f} mm**。收益来自机身世界偏航带来的左右髋心纵向差动。两块足板保持水平。

## A　约束来源、空间核与平面放行

执行稿 11,611 字节，SHA-256 为 {SHA}。任务书 7 处引用、提案 6 处引用与实际传递依赖共 **{len(L["source_files"])} 个文件**完成指纹复核。签批所指负责人执行确认原消息第 8910 行与约定的行指纹一致。缺独立归档比对值的文件显式登记为现场指纹。

上游轮式侧共触任务书第 III 节明确要求实际足体保持水平。机械约束继续采用 CPE—Pitch—I—Roll—S、14 mm 有向偏置及相对 Yaw 锁定。机身空间转姿现作为自由量，旧平面族的机身定姿用于回归。三保留轮及原带点的物理轴、轮心、间隙和法向分载均用 X_End 的两份原解核对。WA-L 悬空零载，其自转相位保持自由。原主轮圆柱模型为 28 mm 宽，轴平时力在中心代表点，两边轮缘各自检查不贯地。轮缘几何条件无新增力点。

WA-R 的正载点为索引 3，其余索引 0、1、2 均零载零隙。保持与允许分离的八种组合均列下表。两侧主轮轮缘法向不等式的和为正载中点法向率的两倍，故两个轮缘率均为零。右主轮与右辅轮相隔的纵向力臂约 0.373012 m，右两轮的法向与侧滑行迫使右 CPE 的世界俯仰和偏航率为零。右轴和轴平面约束固定基座 Y，左主轮侧滑再固定左 CPE 偏航。三个 WA-R 零载端点在所有获准速度下都相切，严格一阶张开的子片为空。更高阶离开仍未验证。

| 组合 | 保持接触的 WA-R 零载索引 | 等价行数 | 原矩阵数值秩 | 合并单边后的等价秩 | 零空间维数 |
|---|---|---:|---:|---:|---:|
{rk}

左右 D 两圆局部子式的保守区间为 **{dd} m²**，OC 负根、右侧轮力臂及两 N16 曲柄主元的独立上下界随表。显式空间坐标可由原物理速度逐量反读，覆盖全部允许切向。7 维核含一维 WA-L 自转，去除后为 6 维构型；再除去共同 X 为 5 维有效形状。纯机身俯仰对本次目标无贡献，但会改变姿态与腿轴窗口。保留水平条件和三轮模式的八个比较域均通过回归。倾斜足板、释放正载轮、增加支点和足底接载超出本轮比较域。

施回原平面约束后，等价秩 20，三输入和去共同 X 后的形状秩 2 均复现。原 24×3 映射最大归一差 **{A["scaled_plane_map_largest_diff"]:.3e}**。共同水平 X 平移对 g、d、S 无贡献。平面 ηS＝**{A["c0"]:.9f}+{A["c1"]:.9f}ρ**，基线 ρX＝**{A["plane_match_X"]["rho"]:.9f}**、ηX＝**{A["plane_match_X"]["eta"]:.9f}**，均在原系数界内。

[指纹与授权](A_原件指纹与执行授权.json) · [约束来源](A_空间约束来源和轮带索引.csv) · [矩阵、分支秩与平面回归](A_空间矩阵秩与平面回归.json) · [主元保守界](A_结构秩主元保守界.json)

## B　材料面、三项命题和窗口代价

令 p、z 为机身 X、Z 的 mm 率，β 为左 CPE 绕世界 +Y 的 rad 率，ωx、ωz 为机身世界 Roll、Yaw 角速度分量。左右髋心的 Y 为 −125／+125 mm，消元得：

- a=Aβ，b=fβ−Kz−125(kL+kR)ωx+250ωz。
- S′=kLz+fβ−125kLωx+125ωz。
- 同收差残差 E=−S′−c₀a−c₁b，化简为 125[kL+c₁(kL+kR)]ωx−125(1+2c₁)ωz。

任意有限 ρ>0 在原平面族有同模式对照，取 a=1、β=1/A、z=(f/A−ρ)/K。实际 A 板槽外材料面由完整 8 个多边形顶点覆盖。每侧材料速度对位置为仿射，竖直率在水平约束下同侧恒等。主见证的左足最低、参考与最高点速度均 **−1 mm／单位进度**，右足均为 **0**，两足世界 Roll、Pitch 率为零。这里是整面一阶下降。

| 同点方向 | 收差效率 ρ | 合计消耗 ηS | 同收差残差 E 保守区间 | S′，正为恢复 |
|---|---:|---:|---|---:|
{rr}

1. **等降足、等收差突破成立。** 主见证用同一冻结系数反代偏航率，代数上维持原 ρX。固定显示数值的 ρ 差误差带包含等号，E 的保守上界严格为负。
2. **保持至少 X 收差率且两个比较阈值均改善成立。** 高收差见证 b−ρX·a 下界 **{robust["X_rho_excess"][0]:.9f} mm**；E 上界 **{robust["E_same_rho"][1]:.9f} mm**，相对原 ηX 的绝对残差上界 **{robust["E_X_absolute"][1]:.9f} mm**。
3. **零消耗和净恢复均有见证。** 主见证 S′ 保守区间 **{bfmt(E["S_derivative_bound"])} mm**。零消耗见证令 z=−(ρ+f/A)/(kL+kR)，S′=0 为同系数代数恒等，显示值直接复算的误差区间包含 0。原平面族的三个局部限制依然成立。

选用 **+1 mm/单位进度** 的机身 Z 分量构造主见证，再将两项净恢复均分。这是可复算代表方向。机身 X／Z 率 **{fmt(E["y"][:2],9)} mm**，机身偏航率 **{E["y"][5]:.12f} rad**，左 CPE 绕 +Y 率 **{E["y"][2]:.12f} rad**，机身 Roll／Pitch 率为零。机身 +X、左足 −X、右足 +X 原留边 **{fmt([Q["m_B"],Q["m_L"],Q["m_R"]])} mm**，沿该方向一阶分别增加 **{fmt(E["absolute_window_signed_derivative"],9)} mm**。ηB+ηL 与 ηS 同点重算差为零。已量化窗口中，机身旋转对数 Z 正侧预计先接近边界，线性尺度约 **{early[0]:.6f}** 单位进度；该值不代表实到窗口。

[分片验收](B_三命题分片验收.csv) · [原向量、材料面及系数界](B_空间方向与效率证据.json) · [机身、关节及足位代价](B_逐窗有符号代价.csv)

## C　独立核验与停点

按原杆长方程、轮心到各材料点的实际力臂及物理曲柄轴独立回代。用世界速度差重组 E，并与原始 Roll／Yaw 消元式核对，最大差 **{maxerr:.3e} mm**。两份 X_End 原静力向量的三保留轮法向下界 **{fmt(loads[0]["lower_N"])} N**，八腿轴和四 N16 最小余量 **{loads[0]["min_leg_Nm"]:.6f}／{loads[0]["min_N16_Nm"]:.6f} N·m**，适用于原静力姿态。横桥／CPE −0.343750 mm 保守包络未分离。全程窗口、步内连续承载、实际止挡、实体避让和足底接载待证。

建议仅将 **等收差且净恢复** 方向提交另案有限步审核，机身偏航窗作为同一关口。A／B／C 新增求解 **0／0／0 次**，新增姿态、有限步、差分探针、配载和严格区间盒均 **0**。累计 **12,375／24,000 次**，原冻结模型完整区间证书 **1 项**，整机 **0 晋级**。现停在三方联合审核。

[原方程独立复核](C_原方程独立复核.json) · [实际调用账及输入终检](执行账与指纹终检.json)
"""
    (OUT/"三方审核报告.md").write_text(doc,encoding="utf8")
    (OUT/"复现.md").write_text("""# 复现

使用原项目 Python 3.12、NumPy、SciPy、mpmath。在本目录运行 python -X utf8 -B main.py，再运行 python -X utf8 -B report.py。两入口读取签批及归档文件，采用同点解析微分、矩阵分解、线性消元和标量误差传播。未导入历史执行入口，不生成姿态或调用配载。报告和派生数据均单独存放在本目录。
""",encoding="utf8")
    manifest={p.name:dict(bytes=p.stat().st_size,sha256=h(p.read_bytes())) for p in sorted(OUT.iterdir())
              if p.is_file() and p.name!="交付_SHA256.json"}
    out("交付_SHA256.json",manifest)
    print("review verified",len(manifest),len(L["source_files"]),len(A["named_branches"]))

if __name__=="__main__":
    review()

