"""Independent algebraic spot checks and review decisions, no new states."""
from audit_inputs import OUT, h, output, SEAL
import json
import numpy as np

def read(name):
    return json.loads((OUT/name).read_text(encoding="utf-8-sig"))
def maxabs(v):
    return float(np.max(np.abs(np.asarray(v)),initial=0))
def describe():
    data=read("B_原量纲矩阵与速度回代.json")
    st=read("A_状态与指纹.json")
    load=read("C_同帧格力与传力回读.json")
    bud=read("输入终检与调用账.json")
    assert len(data)==len(st["states"])==8
    r=data[5]
    vv=np.array(r["directions"][0]["velocity"])
    a=r["directions"][0]
    b=r["directions"][1]
    row7=data[6]["directions"]
    row8=data[7]["directions"]
    frozen=st["frozen_geometry"]
    wheel_fraction=frozen["w"]
    plan=r["tangent"]["points"]
    C_E=np.array(plan[0]["E"])-plan[0]["C"]
    ratios=[(p["C"][2]-p["O"][2])/(p["C"][0]-p["O"][0]) for p in plan]
    bend=vv[15]
    slope=np.cross([0,1,0],C_E)
    g_equation=(1-wheel_fraction)*slope[2]*bend
    d_height=(ratios[1]-ratios[0])*vv[2]
    d_fold=-(slope[0]+ratios[0]*wheel_fraction*slope[2])*bend
    assert abs(g_equation-a["g_dot_mps"])<1e-13
    assert abs(d_height+d_fold-a["d_dot_mps"])<1e-13
    assert maxabs(np.asarray(r["tangent"]["raw"])@vv)<2e-15
    assert maxabs(np.asarray(a["common_X_translation"]["left_right_mps"])-1)<2e-15
    assert abs(a["common_X_translation"]["delta_mps"])<2e-15
    assert a["status"]==b["status"]=="严格联合改善"
    assert all(maxabs(x["floor_vertices_velocity_mps"][0])<1e-12 for x in row8)
    tau=np.asarray([k["tau_Nm"] for k in load[5]])
    assert maxabs(tau[1]-tau[0])<1e-13
    matrices=[v["archive_matrix_max_difference"] for v in data[:2]]
    out=dict(row=6,s=r["s"],anchor=r["key"],reference="固定原 C1 s=17/1024",
        start_gap_left_mm=r["gap_left_mm"],start_d_mm=r["abs_delta_X_mm"],
        shape_analytic=dict(g_mm_per_lambda=1000*g_equation,delta_height_mm_per_lambda=1000*d_height,
            delta_fold_mm_per_lambda=1000*d_fold,delta_sum_mm_per_lambda=1000*(d_height+d_fold),max_matrix_residual=a["global_raw_residual"]),
        body_dot_world_mm_per_lambda=(1000*np.asarray(a["body_linear_world_mps"])).tolist(),
        two_leg_torque_difference_Nm=maxabs(tau[1]-tau[0]),original_anchor_matrix_differences=matrices,
        first_linear_bound=a["first_linear_boundary"][0],candidate_count=1,authorized_finite_steps=0,
        followup_validity="仅建议另审原窗内有限步，未取得首足共触、载荷交接或整机切换",
        task_SHA256=SEAL,ledger=bud["cumulative"])
    output("决策与独立解析复核.json",out)
    base=load[5][0]
    rst="\n".join("| "+str(r["row"])+" | "+f'{r["gap_left_mm"]:.6f}'+" | "+f'{r["abs_delta_X_mm"]:.6f}'+" | "+
                  f'{1000*r["directions"][0]["g_dot_mps"]:+.6f}'+" | "+f'{1000*r["directions"][0]["d_dot_mps"]:+.6f}'+" | "+
                  r["directions"][0]["status"]+" |" for r in data)
    shaft="\n".join(f"| {name} | {base['angle_deg'][i]:+.6f} | {base['tau_Nm'][i]:+.6f} | {base['margin_Nm'][i]:.6f} | {a['signed_axis_deg_s'][i]:+.6f} |"
               for i,name in enumerate([f"{s}_M{i}" for s in "LR" for i in range(1,5)]+[f"{s}_N16_{i}" for s in "LR" for i in (1,2)]))
    txt=f"""# Paraxis O7P7–N16 三轮支撑联合改善方向专项 · 三方审核

**建议只将第 6 行、固定原 C1 参考的方向提交另案有限步审核。** 在冻结三轮模型与原绝对窗内，该方向同时降低物理左足净空并缩小两足相对纵向偏差。第 6 行已有两份同姿三轮正载见证。新方向只完成一阶验证，足板共触、同姿零载转正载及完整切换仍待证。

## A · 归档状态锁定

签批稿 **13,538 字节**，SHA-256 `{SEAL}`。核查上一轮交付清单 45 项及本次读取的直接和传递输入，八个原状态逐行锁定。第 2 与第 6 行同为 `s=17/1024`，种子、姿态、足隙、轮相位和载荷见证各自独立。正式粗站第 7、8 行均无同姿配载，原归档也未为它们指定轮相位。另有后处理版本时，保留两个独立原向量键，不把载荷表误作另一个姿态。上轮 30 次额外调试点全部排除，封存余额为 152 次。

[八行状态与配载版本](A_八行状态与配载版本.csv) · [状态、实际读取与输入指纹](A_状态与指纹.json)

## B · 同点方向

取无量纲局部推进变量 λ。下表为固定参考进度时每单位 λ 的导数，λ 尚无实际时标。以机身竖向导数及左 CPE 俯仰导数指定方向尺度，平面 X 速度按两足偏差均值的一阶变化取零。第 8 行使用左足完全固定条件。速度矩阵分解统一按 0.1 m/s 与 1 rad/s 缩放。

| 行 | 左足净空 mm | 相对纵向偏差 d mm | 净空导数 mm/λ | 偏差导数 mm/λ | 结论 |
|---:|---:|---:|---:|---:|---|
{rst}

第 6 行固定参考的机身世界 X／Z 导数为 **+210.297021／−100.000000 mm/λ**，左 CPE 绕世界 +Y 为 **+0.040000 rad/λ**。左右足世界 X 导数分别为 **+12.143076／−12.143076 mm/λ**，左足最低材料面为 **−7.749187 mm/λ**。机身降低对 d 的贡献为 **{d_height*1e3:+.6f} mm/λ**，左折叠对 d 的贡献为 **{d_fold*1e3:+.6f} mm/λ**。共同 X 平移只调均值 m，独立代回得 Δ 导数为零。原 C1 参考推进的同点对照取 `ds/dλ=0.1`，相同的两项改善率仍成立。参考体旋转用世界左角速度差及旋转对数左雅可比逆，表中未把世界角速度直接填作姿态窗分量导数。

第 6 行三保留轮的法向、滚动和侧滑行与双腿闭链回代，原量纲最大分量 **{a["global_raw_residual"]:.3e}**。四档秩阈值均得 **16**，解析方向直接逐行回代。两个零载锚点与原存档矩阵的最大逐项差量为 **{matrices[0]:.3e}／{matrices[1]:.3e}**，原矩阵含历史数值导数，本次采用同状态解析矩阵。第 6 行的两个负号均超出冻结模型的算术误差保护量 **{a["diagnostic_rounding_guard_mps"]*1e3:.3e} mm/λ**。该量只覆盖算术及原值重建。受测方向的三条轮轴和滚动相位速率按各自宿主记账，也保留了左辅轮各胎带的开隙速率。第 1、2 行的 d 初值为零，严格减小在定义上无方向；表列的降足折衷只说明所给向量，降足且 d 不增仍未证。

第 6 行两足 X 的绝对窗口余量各 **1.334268 mm**，随该向量均增大。机身 +X 原窗余量 **9.231890 mm**，首先耗尽的一阶预计为 **λ={a["first_linear_boundary"][0][0]:.6f}**。按同一导数仅相当于约 0.340 mm 的降足量，尚不足以接地。两者均为线性外推。第 7 行两足 X 各超 **0.087208 mm**，固定参考的向内率各 **15.950500 mm/λ**，但机身 Z 留边仅 **0.100000 mm**，该向量线性走完该留边以前尚未回窗。

第 8 行的 8 mm A 板下表面以实际开槽多边形的 8 个顶点与刚体平面检查，最低面名义高度 **约 0 mm**，高差在归档接触误差内。水平足板的角速度只沿世界 Z，故下表面各点共同垂向；本例左足三向原点速度与世界 Yaw 速度均为零，各顶点速度均近零。由仿射刚体速度，上述结论覆盖槽外全部有效材料，并同时满足无贯地、全板保持接触及足底平面内固定。固定 s 时左足 X、Z 偏差导数为零，右足 X 为 **−47.079579 mm/λ**。参考进度推进时，左 X／左 Z／右 X 的向内率为 **+37.290677／+2.177903／−9.788902 mm/λ**，左足地面实际位置仍固定。此处两足 X 各越窗 **18.158127 mm**，左 Z 越窗 **0.417842 mm**，机身 Z 余量 **0.100000 mm**。这些是超窗构型的诊断，没有足底取载见证。

[方向及逐项窗口](B_方向及窗口逐行表.csv) · [原量纲矩阵、材料点和速度回代](B_原量纲矩阵与速度回代.json) · [独立解析复核及决策](决策与独立解析复核.json)

## C · 同点载荷与执行器输入

第 6 行配载键为 `B3_释放后探针4`（HiGHS IPM）与 `D3_三轮最小已查足隙独立复配`（HiGHS DS），十二轴力矩与三轮合力复核差量均为 **0**。物理 WM-L、WM-R、WA-R 的法向下界为 **69.738224／29.460488／47.948883 N**。WA-L 三向力为零，两脚实际 1,440 格逐格三向力均为零。最大浮基残差为 **2.842e−14 N／1.776e−15 N·m**，分体残差与杆两端反力按原键保留。臀部控制轴 L_M3、L_M4 近并列，最小余量 **6.301498 N·m**。N16 左侧两轴近并列，最小余量 **9.985868 N·m**。数值仅适用于这组定姿零足载分配，尚无沿新向量的力矩导数、分载延续、内部自应力变化及持续载荷下界。

| 物理输出轴 | 同帧角度 ° | 同帧有符号矩 N·m | 名义余量 N·m | 固定参考方向的局部角率 °/λ |
|---|---:|---:|---:|---:|
{shaft}

实际进度率已知后，输出转速按 `rpm = (d角度°/dλ)·(dλ/dt)/6` 换算，保持时长及占空比待定。O₁/O₂/F/E 扳手表逐组保留作用端与世界参考点。每台 220～250 g 的设计质量、减速效率、折算惯量、安装空间和热容量等待后续实据。当前 650 g/足模型中的驱动本体仍按 210 g/台。N16 实体止挡角及横桥／CPE 保守净距约 −0.344 mm 的包络问题仍待机械取证。

[逐行三类证据矩阵](C_三类证据矩阵.csv) · [十二轴和轮载](C_十二轴与轮载同帧表.csv) · [O₁/O₂/F/E 世界系扳手](C_四接口世界系扳手.csv) · [同帧格力与分体残差](C_同帧格力与传力回读.json)

## 决策与停点

1. 建议另审第 6 行原窗内定向有限步。最小补证是从同一三轮正载状态出发，保持原装配分支、轮相位及无滑约束，验证一个方向一致的有限步，同时核对机身 X、三轮正载与十二轴裕量。原路径第 5 至第 6 行的净空下降，但相对纵向偏差从 30.615 mm 增到 37.331 mm。旧节点仅证明原路径的有限覆盖。
2. 本轮没有证据显示第 6 行已碰到足位 X 或 N16 容量边界。扩窗是否需要，以后续有限步先触哪个实际约束判断。原 450 mm 入口到左足共触的约 **11.485 mm** 剩余净空及随后取载仍需独立验证。
3. A、B、C 新增求解均 **0 次**，新增姿态、显式试点、差分、严格区间盒、配载与质量回代均 **0 次**。累计 **12,365／24,000 次**，原冻结区间证书 **1 项**，整机 **0 晋级**。本专项推荐 **1 个另审起点及方向**，到此提交联合审核。

[输入终检与调用账](输入终检与调用账.json) · [复现说明](复现.md)
"""
    (OUT/"三方审核报告.md").write_text(txt,encoding="utf8")
    (OUT/"复现.md").write_text("""# 复现

在本目录用原项目 Python 3.12、NumPy 和 SciPy 环境运行以下指令。

```powershell
python -X utf8 -B ./run_review.py
python -X utf8 -B ./report.py
```

前者按 A→B→C 审核签批归档与原调用账，读取八行，用冻结公式在原点解析建立矩阵后按原量纲回代，并提取归档同帧配载。后者用独立的平面长度微分公式交叉验证第 6 行并生成报告。禁止调用历史优化、闭环和碰撞采样入口。C1 参考姿态使用端点间线性平移和相对旋转插值。锚点质量部件中已存的杆件中点确定冻结杆长，固定足踝参考角使用已存第 6 行 CPE 绝对俯仰与归档踝角反读，并在同批档案及 N16 实际杆长上独立回读。第 7、8 行仅为签批点名的粗站，分配表不会用其他行补载荷。

数值方向尺度为局部 λ；角率列只有在指定真实推进率后才有实际时间意义。矩阵、窗口与力值文件均为 SI，表内另标 mm 或角度。历史文件只读，输出均在本目录。
""",encoding="utf8")
    items={p.name:dict(bytes=p.stat().st_size,sha256=h(p.read_bytes())) for p in sorted(OUT.iterdir())
        if p.is_file() and p.name!="交付_SHA256.json"}
    output("交付_SHA256.json",items)

if __name__=="__main__":
    describe()

