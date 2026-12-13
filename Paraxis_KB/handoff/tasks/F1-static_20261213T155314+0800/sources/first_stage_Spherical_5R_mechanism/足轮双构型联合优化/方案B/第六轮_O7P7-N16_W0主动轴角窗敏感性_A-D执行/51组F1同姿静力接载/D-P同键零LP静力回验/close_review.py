"""Close the review from saved evidence, without reopening physical validation."""
from math import ceil, floor

import numpy as np

from review_once import (CALL_ID, HERE, MATRIX_SHA, ORIGINAL, RAW_NAME, RAW_SHA, TAPE,
                         TOTAL, fp, obj, rows, save)

RESULT = "D-P_完整正载验收.json"
VECTOR = "D-P_补正向量与误差.json"
ERROR = "D-P_全部工作行与边界误差.npz"


def close():
    prior = obj(ORIGINAL / "交付指纹.json")
    assert all(fp(ORIGINAL / name) == wanted for name, wanted in prior.items())
    tape = rows(TAPE)
    assert [r["event"] for r in tape] == [
        "start", "synthetic_pass", "inputs_pass", "static_review_reserve",
        "arithmetic_reserve", "arithmetic_return", "verdict"]
    assert all(r.get("LP", 0) == 0 for r in tape)
    for row, filename in zip((1, 2, 3, 5, 6), (
            "合成配置序列化验收.json", "D-P同键回验_入口核验.json",
            "D-P同键回验_一次执行预占.json", VECTOR, RESULT)):
        assert tape[row]["evidence"] == fp(HERE / filename)["sha256"]
    result, update = obj(HERE / RESULT), obj(HERE / VECTOR)
    raw = obj(ORIGINAL / RAW_NAME)
    assert result["passed"] and result["right_positive"] and result["issues"] == []
    assert result["call_id"] == update["call_id"] == raw["call_id"] == CALL_ID
    assert result["raw_return_sha256"] == update["source_raw_sha256"] == RAW_SHA
    assert result["D_P_work_matrix_sha256"] == update["D_matrix_sha256"] == MATRIX_SHA
    assert result["work_constraint_error_sha256"] == fp(HERE / ERROR)["sha256"]
    v = np.array(update["full_4321"])
    e = np.array(update["component_error_4321"])
    source = np.array(raw["x"])
    mask = ~np.isin(np.arange(4321), update["correction"]["columns"])
    assert np.array_equal(v[mask].view(np.uint64), source[mask].view(np.uint64)) and np.all(e[mask] == 0.)
    assert np.array_equal(v, result["corrected_full_4321"])
    assert v.shape == e.shape == (4321,)
    assert result["original_row_count"] == 11553 and result["original_variable_count"] == 4321
    with np.load(HERE / ERROR, allow_pickle=False) as audit:
        fixed = audit["exact_zero_mask"]
        assert len(audit["row_excess_with_guard"]) == 11553
        assert len(audit["lower_excess_with_guard"]) == len(audit["upper_excess_with_guard"]) == 4321
        assert int(fixed.sum()) == result["strict_zero_variable_count"] == 144
        assert np.all(v[fixed] == 0.) and np.all(e[fixed] == 0.)
    lower, upper = result["right_normal_conservative_interval_N"]
    assert 0 < lower <= upper < 1. and not result["at_least_1_N"]
    axis = result["axis_capacity_lower_Nm"]
    k = int(np.argmin(axis))
    w = result["N16_part_force_check"]
    l_print = floor(lower * 1e13) / 1e13
    u_print = ceil(upper * 1e13) / 1e13
    assert l_print <= lower <= upper <= u_print
    left = result["normal"][0]["nominal_N"]
    cp = result["C_P_right_normal_conservative_interval_N"]
    margins = result["weighted_cop_lower_Nm"]
    e6 = result["original_eq_residual"]
    balance_force = max(map(abs, e6[:3]))
    balance_moment = max(map(abs, e6[3:]))
    report = f"""# Paraxis W0 · 51 组 D-P 同键零 LP 回验

**+16 mm F1 取得 D-P 独立可辨右足正载见证，提交分析 Agent 1 独立审核。**

在 ±51° 数学窗下复用物理键 {result["physical_key"]}。右足名义法向力为 {result["normal"][1]["nominal_N"]:.16f} N，保守区间向外取整为 **[{l_print:.13f}，{u_print:.13f}] N**。保守下界严格大于零，尚未达到 1.0 N。左足名义法向力为 {left:.12f} N，四轮零力。C-P 的同姿态右足保守区间为 [{cp[0]:.16g}，{cp[1]:.16g}] N，两份格力分别保存。

| 原验收项 | 结果 |
|---|---|
| 世界原点六维平衡 | 最大力残差 {balance_force:.3e} N，最大力矩残差 {balance_moment:.3e} N·m |
| 完整工作不等式与变量边界 | 11,553 条、4,321 项，最大保守超额分别为 {result["max_original_work_row_excess"]:.3e} 和 {result["max_original_work_variable_excess"]:.3e}，原容差 10⁻⁷ |
| 两足单边、压力、摩擦与 CoP | 全部通过，峰压 {result["peak_pressure_kPa"]:.6f} kPa，左、右足最小加权 CoP 保守余量分别为 {min(margins[0]):.9f} 和 {min(margins[1]):.9f} N·m |
| 十二轴容量 | 最小保守余量 {axis[k]:.9f} N·m，控制轴 {result["axis_names"][k]} |
| 同帧承力接口 | O₁／O₂／F／E、双杆两端和支承通过。最大支承力、力矩残差分别为 {w["support_N"]:.3e} N 和 {w["support_Nm"]:.3e} N·m |

合成配置通过 HighsDebugLevel 四种值与 ObjSense 的落盘回读，未登记的类型仍会判退。原技术停点、HiGHS 返回与计量原档保留，原始向量 {RAW_SHA} 和工作矩阵 {MATRIX_SHA} 已复核。按原规则完成一次六列算术校正，非校正列逐位保持一致。新增 LP **0 次**，总账 **12,530／24,000 次**，余额 **11,470 次**。

本轮验收范围是同一 F1 姿态的右足独立正载。零载至正载的全格力凸组合仍待单独审核。

- [合成配置序列化验收](合成配置序列化验收.json)
- [完整格力、力矩与承力接口](D-P_完整正载验收.json)
- [全部工作行及变量边界误差](D-P_全部工作行与边界误差.npz)
- [一次算术校正与误差](D-P_补正向量与误差.json)
- [原始技术停点](../D-P原预留槽独立正载/联合审核报告.md)
- [本轮调用账](D-P同键回验_调用账.json)
"""
    with (HERE / "联合审核报告.md").open("x", encoding="utf8", newline="\n") as f:
        f.write(report)
    save("D-P同键回验_调用账.json", dict(
        physical_key=result["physical_key"], original_call_id=CALL_ID, original_D_P_LP=1,
        new_LP=0, arithmetic_corrections=1, static_review_count=1, passed=True,
        right_accepted_lower_N=lower, right_conservative_interval_N=[lower, upper],
        at_least_1_N=False, cumulative=TOTAL, remaining=24000 - TOTAL,
        original_evidence_intact=True, same_pose_convex_transfer_reviewed=False,
        independent_review_pending=True, complete_acceptance_sha256=fp(HERE / RESULT)["sha256"]))
    entries = {p.name: fp(p) for p in HERE.iterdir() if p.is_file()}
    save("交付指纹.json", entries)
    assert all(fp(HERE / name) == wanted for name, wanted in entries.items())
    print("D-P archived review accepted", lower, upper, "total", TOTAL)


if __name__ == "__main__":
    close()
