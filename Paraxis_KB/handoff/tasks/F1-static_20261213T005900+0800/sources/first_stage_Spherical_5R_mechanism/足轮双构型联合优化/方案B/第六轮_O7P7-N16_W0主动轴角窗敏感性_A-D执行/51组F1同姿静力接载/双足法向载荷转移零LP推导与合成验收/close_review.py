"""Write the independent review handoff without producing any F1 forces."""
from pathlib import Path
import json
import numpy as np

from transfer_model import HERE,fp,obj,save


def main():
    evidence=obj(HERE/"F1原矩阵只读推导.json")
    tests=obj(HERE/"双足法向化简合成验收.json")
    positive=obj(HERE/"合成正载完整格力及误差.json")
    for pack in (evidence["source_fingerprints"],tests["reviewed_kernel_fingerprints"]):
        for p,value in pack.items():
            assert fp(Path(p))==value
    assert evidence["round_total"]==12528 and evidence["archived_embedding_guard"]
    assert evidence["new_F1_vectors"]==evidence["LP"]==tests["project_LP"]==tests["synthetic_LP"]==0
    assert evidence["F1_positive_load"]=="undetermined" and not evidence["reverse_equivalence_proved"]
    e=np.asarray(positive["synthetic_component_error_4321"])
    y=np.asarray(positive["synthetic_full_4321"])
    assert len(y)==len(e)==4321 and np.all(e>=0.) and positive["passed"]
    assert len(positive["reduced_synthetic_1393"])==1393
    assert np.all(y[:-1].reshape(-1,3)[:,:2]==0.)
    assert positive["physical"]["wheel_forces_N"]==[[0.]*3]*4
    assert positive["physical"]["normal"][1]["lower_N"]>0.
    full=positive["full_check"]
    assert full["original_inequality_count"]==11553 and full["original_variable_count"]==4321
    assert sum(t["accepted"] for t in tests["cases"].values())==1
    lo,hi=evidence["necessary_left_CoP_shift_at_query_upper_range_world_mm"]
    a,b=evidence["left_material_world_y_m"]
    s=evidence["working_right_query_upper_N"]
    Rmin=evidence["working_right_CoP_rect_world_lo_m"][1]
    minimal_reload=s*(Rmin-b)/(b-a)
    effects=evidence["original_axis_tangent_operator_not_factored_by_whole_body_tangent_wrench_max_coefficient_Nm_per_N"]
    warn=tests["cases"]["propagation_exceeds_original_work_bound_tolerance"]
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write(f"""# Paraxis W0 · 双足法向转移零 LP 推导与合成验收

**原格序回填和合成验收通过。归档 +16 mm F1 的右足可辨正载仍未决。** C-Z 与 D-Z 同姿零载见证继续有效，C-P 迭代停点原样保存。

## 双足平衡与左足卸载方向

令右足初始为零，新增格力为 rⱼ≥0，右足总法向力为 S。令 dᵢ 为左足相对原零载姿态各格的有符号增量。两足作用在同一水平面，重力及整机位姿固定。在精确静平衡模型中，需同时满足以下关系。

- Σdᵢ = −S，Σrⱼ = S。
- Σxᵢdᵢ = −Σxⱼrⱼ，Σyᵢdᵢ = −Σyⱼrⱼ。两式分别保持由法向力产生的 My、Mx。
- 若从归档浮点向量作增量计算，平衡增量的右端应按原六维残差写成 b − A·x₀。不能把已知舍入残差硬置为零。

两足有效材料在世界 Y 的最近间隔 **{1000*evidence["positive_y_separation_m"]:.3f} mm**。如果左足每格都只能减载，所撤载的横向重心只能在左足有效材料范围内，无法与右足新增正载重心重合。因此在纯法向模型中，左足总载荷下降时，部分左足格仍必须增载。单独固定左足原 CoP 也不能满足横向平衡。

设原总载 F、原合力作用点 p₀、右足新 CoP pᵣ，则左足新 CoP 为 (F·p₀ − S·pᵣ)/(F − S)。在旧查询工作上界 **{s:.8f} N**，将右足工作 CoP 矩形代入，左足 CoP 相对原点的必要世界 X 位移包络为 **[{lo[0]:.6f}, {hi[0]:.6f}] mm**，Y 位移包络为 **[{lo[1]:.6f}, {hi[1]:.6f}] mm**。仅由横向材料极值和右足最小允许 CoP 还可得，左足所有增载格的合计至少为 **{minimal_reload:.6f} N**，同时左足仍需净卸载 S。上述数值是必要条件包络，没有构造 F1 格力。

## 化简与回填

从 4,321 个原变量保留左、右各 696 个有效法向格力和原容量余量变量，合计 **1,393 列**。以原材料数组顺序映射，切向量和 48 个切除格的三个分量均为精确零。合力矩约束保留 **Fz、Mx、My**，秩为 3。Fx、Fy、Mz 的对应系数和右端为结构零。

在绝对格力非负的坐标下，11,520 条摩擦分面行自动成立，化简内部仍保留 **33 条不等式**，分别为两足 8 条 CoP、24 条轴矩容量和 1 条右足法向上限。法向力及承压工作上下界和容量余量变量原界完整保留。若改写为左足增量变量，所有这些上下界都须按基点平移。回填验收覆盖原 **11,553 条不等式**及 **4,321 个变量边界**，并用原六维、物理压力、摩擦、CoP 和十二轴阈值验收。

## 合成验证

7 个合成用例中，允许左足局部增载的正例通过。纯减载、右足过压、右足 CoP 越界、容量越界和原摩擦分面越界分别被拒绝。另有一例在名义压力仍满足物理上限时，误差传播使工作变量上界超额 **{warn["guarded_overrun_N"]:.9e} N**，超过 **10⁻⁷**，同样拒绝。

合成正例从 1,393 维回填到 4,321 维，只做一次原幅值及误差口径的三法向列算术校正，右足保守下界 **{positive["physical"]["normal"][1]["lower_N"]:.12f} N**。六维平衡、原工作行、两足压力及摩擦、CoP 和十二轴容量均通过。完整格力、逐格误差和回填原量均标注为合成。

## 等价性与停点

化简可行向量经过回填和原容差验收，可以作为原 C-P 的见证。反向等价未证。对于已有切向力的原问题，令每格切向力归零可保持整个水平共面系统的净平衡和法向 CoP。两脚间相互抵消的切向力与偏航力矩仍可能改变各自的力矩传递。冻结 C-P 轴矩系数对整机零合切向扳手子空间的最大非零投影系数为 **{max(effects):.9g} N·m/N**，说明不能仅凭整机平衡证明十二轴容量在该投影下始终保持。该系数诊断未构造接触力方向的 F1 实例，也未证明实际容量越界。

本轮实案 LP、合成 LP、F1 新格力和实案校正均为 **0**。总账 **12,528／24,000 次**，余 **11,472 次**。替代 C-P 实案槽须另行授权，D-P 继续封存。提交分析 Agent 1 独立审核。

[冻结矩阵、列映射及必要条件](F1原矩阵只读推导.json) · [合成验收](双足法向化简合成验收.json) · [合成格力及误差](合成正载完整格力及误差.json) · [交付指纹](交付指纹.json)
""")
    files={p.relative_to(HERE).as_posix():fp(p) for p in sorted(HERE.rglob("*")) if p.is_file()}
    save("交付指纹.json",files)
    assert all(fp(HERE/name)==card for name,card in files.items())
    print("Read-only derivation and synthetic review filed. F1 unchanged; audit files",len(files),
          "minimum left redistributed increment N at the given right cap",minimal_reload)


if __name__=="__main__":
    main()