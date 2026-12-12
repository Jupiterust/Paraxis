"""Recheck ratio conditions independently using persisted endpoint coefficients."""
from csv import DictReader
from fractions import Fraction
from pathlib import Path
from math import fsum
from diagnose_ratio import HERE,fp,obj,write,Z,P,M,KEY


def main():
    q=obj(HERE/"载荷转移比例与误差机读.json")
    for p,h in q["source_fingerprints"].items():
        assert fp(Path(p))==h
    assert q["math_total"]==12529 and q["LP"]==q["construction_of_new_F1_grid_vectors"]==q["new_corrections"]==0
    assert q["preserved_original_positive_status"]=="undecided" and q["no_new_physical_witness"]

    table={}
    with (HERE/"原工作行与边界比例系数.csv").open(encoding="utf-8-sig",newline="") as f:
        for row in DictReader(f):
            table.setdefault(row["item"],[]).append(row)
    assert {name:len(rows) for name,rows in table.items()}==dict(work_lower=4321,work_upper=4321,work_rows=11553)
    exact={}
    limit=Fraction("0.0000001")
    for k,group in table.items():
        assert [int(r["zero_based_id"]) for r in group]==list(range(len(group)))
        for r in group:
            y=float(r["guarded_slack_at_rejected_CP"])
            v=float(r["guarded_slack_at_CZ"])
            if v==float("inf") or y>=-1.e-7:
                continue
            d0=Fraction(r["guarded_slack_at_CZ"])
            d1=Fraction(r["guarded_slack_at_rejected_CP"])
            exact[(k,int(r["zero_based_id"]))]=(limit+d0)/(d0-d1)
    assert list(exact)==[("work_upper",14),("work_upper",77)]
    order=sorted(exact,key=exact.get)
    assert order[0]==("work_upper",14)
    exact_caps={str(k[1]):float(v) for k,v in exact.items()}
    assert all(abs(q["work_upper_14_77"][p]["affine_cap"]-n)<1.e-15 for p,n in exact_caps.items())
    assert Fraction("0.436831")<min(exact.values())
    # Right-foot endpoint sum comes from the originals, with no new grid;
    # check the certified coefficient independently using archived bounds.
    zerof= obj(Z/"C-Z固定三列_补正向量与误差分项.json")["full_corrected_4321"][2162:4320:3]
    endf= obj(P/"替代C-P_补正向量与误差.json")["full_4321"][2162:4320:3]
    assert fsum(zerof)==0. and abs(fsum(endf)-.99999998)<1.e-15
    assert q["right_force_analytic_lower_per_ratio_N"]<fsum(endf)
    for h in (.125,.4):
        # Compare interval tests from already stored margins. This never
        # constructs a candidate 4321-vector or applies a correction.
        for ports in q["port_affine_checks"]:
            for test in ports["conservative_residual_group_bounds"].values():
                z,p=test["bounds_at_archive_endpoints"]
                assert (1-h)*z+h*p<test["original_tolerance"]
    write("比例条件独立算术复核.json",dict(physical_key=KEY,derived_limits_from_decimal_row_coefficients=exact_caps,
        most_limiting="left working upper bound original 14",both_ratios_compared_to_unchanged_tolerance=float(limit),
        discrete_inventory={name:len(v) for name,v in table.items()},right_normal_at_CZ_N=fsum(zerof),
        diagnostic_right_endpoint_N=fsum(endf),LP=0,new_candidate=0,applied_corrections=0))
    report(q)
    manifest={p.name:fp(p) for p in sorted(HERE.iterdir()) if p.is_file()}
    write("交付指纹.json",manifest)
    assert all(fp(HERE/name)==e for name,e in manifest.items())
    print("Read-only audit closed; original hashes intact:",len(q["source_fingerprints"]),"delivery files",len(manifest))

def report(q):
    cc=q["work_upper_14_77"]
    a,b=q["comparison_example_right_interval_N"]
    ratio=q["upper_ratio_from_work_edge_envelope"]
    sq=q["safe_ratio_upper_rounded_down"]
    pe=q["port_affine_checks"]
    worst=max(max(max(v["bounds_at_archive_endpoints"]) for v in a["conservative_residual_group_bounds"].values()) for a in pe)
    lb=q["right_force_analytic_lower_per_ratio_N"]
    ub=q["right_force_analytic_upper_per_ratio_N"]
    from math import floor,ceil
    a=floor(a*1.e12)/1.e12
    b=ceil(b*1.e12)/1.e12
    # Guard each displayed digit in the downward or upward direction.
    display_lb=floor(lb*1.e12)/1.e12
    display_ub=ceil(ub*1.e12)/1.e12
    text=fr"""# Paraxis W0 · +16 mm F1 零 LP 载荷转移比例诊断

**存在满足本次解析条件的正比例。** 在同一归档姿态下，令 s 表示从已通过的 C-Z 向量沿替代 C-P 判退候选方向的比例。原工作边界与误差包络给出的控制上限约为 **{ratio:.10f}**，向下保留六位为 **{sq:.6f}**。**s ∈ [0.125, 0.4]** 是远离端点的诊断区间。右足法向力保守下界严格为正，各项原工作约束及原承力残差判据均有解析余量。本轮仅交比例与误差条件，右足正载的完整见证仍待另行授权生成并回验。

## 原路径、误差与工作边界

物理键为 {KEY}。比例 s=0 对应已通过的补正后 C-Z，s=1 对应已判退的补正后替代 C-P。两份归档分别含容量余量变量，4,321 维的整个仿射关系均沿这两个端点，包含该变量。原矩阵、物理约束、右足查询上限与工作容差不变。

将分量误差写为 (1−s)e_Z + s e_P，并额外对二进制浮点计算两端加权和的舍入向外保护。符号抵消不减小误差幅值。原矩阵的两端行值和传播项采用补偿求和，并计入矩阵行评估舍入。对任一工作行或边界，以 g_Z、g_P 表示已经计入保护的原约束超额。当 g_Z ≤ 10⁻⁷ 且 g_P > 10⁻⁷ 时，足够条件为 s ≤ (10⁻⁷−g_Z)/(g_P−g_Z)。不合规端点只作为方向来源，逐项求交由同一原容差判定。

| 左足零基原列（格号） | C-Z 保守工作上界超额（N） | 判退 C-P 保守工作上界超额（N） | 本项比例上限（约） | 取 s=0.4 的保守超额（N） |
|---|---:|---:|---:|---:|
| 14（4） | {cc["14"]["endpoint_work_excess_bound_N"][0]:.9e} | {cc["14"]["endpoint_work_excess_bound_N"][1]:.9e} | {cc["14"]["affine_cap"]:.10f} | {cc["14"]["excess_bound_at_s_0p4_N"]:.9e} |
| 77（25） | {cc["77"]["endpoint_work_excess_bound_N"][0]:.9e} | {cc["77"]["endpoint_work_excess_bound_N"][1]:.9e} | {cc["77"]["affine_cap"]:.10f} | {cc["77"]["excess_bound_at_s_0p4_N"]:.9e} |

左足列 14 控制比例，列 77 为次紧。其余工作上下界和全部 11,553 条工作不等式在该包络下无更紧比例限制。s=0.4 的列 14 距原容差仍约 **8.43×10⁻⁹ N**。这些比值是受检方向上的保守判据上限。

## 正载条件及承力口径

- **右足正载。** C-Z 右足严格零力，替代候选右侧校正误差为零。计入加权和与总和舍入后，右足法向区间受 **s × [{display_lb:.12f}, {display_ub:.12f}] N** 包络。对 s=0.4，只由该系数计算的区间为 **[{a:.12f}, {b:.12f}] N**。未对该比例生成格力。
- **工作约束与接触。** 六维平衡按 C 参考点和世界原点分别传播，保守残差上界均低于原力和力矩容差。两端的严格零格、切向零力及四轮零力沿比例保持。逐格法向、物理压力、原摩擦分面、两足加权 CoP 及十二轴容量均以原阈值检查。加权 CoP 采用半空间形式，右足零载端无须除以法向力。
- **同帧承力。** 冻结姿态下，O₁/O₂/F/E、杆端及支承分量可写成各足六维接触扳手的仿射函数。用原刚体变换、杆传力与支承方程建立系数，只对两份原档做一致性对照。接触格误差、力臂源误差及浮点保护传播到承力接口，并使用同一格力误差对独立轴矩与原轴矩映射的差值取界。最紧接口组的保守残差小于 **{ceil(worst*1.e10)/1.e10:.7g}**，此处由独立踝轴力矩对照控制，原容差为 \(10^{{-6}}\) N·m。机读原量逐组保留力／矩单位与阈值。本结论沿用原静力接口和容量口径。

## 停点

本次新增 LP、新 F1 格力和算术校正均为 **0**。总账 **12,529／24,000 次**，余 **11,471 次**。原 C-P 判退与两份零载见证保留，**D-P 继续封存**。本次依赖冻结模型及给定的归档误差，未对内点逐格生成力或完成完整见证验收。提交分析 Agent 1 独立审核。

[比例及误差机读数据](载荷转移比例与误差机读.json) · [原工作行与边界系数](原工作行与边界比例系数.csv) · [独立算术复核](比例条件独立算术复核.json)
"""
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write(text)

if __name__=="__main__":
    main()