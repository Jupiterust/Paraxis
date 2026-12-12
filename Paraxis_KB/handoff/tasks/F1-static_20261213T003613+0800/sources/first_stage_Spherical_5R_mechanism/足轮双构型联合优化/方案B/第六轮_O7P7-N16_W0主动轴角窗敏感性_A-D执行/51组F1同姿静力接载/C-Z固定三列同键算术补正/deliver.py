"""Close the one arithmetic call and recheck the stored result without an update."""
import os
from fixed_entry import (HERE, RAW, MATRIX, PRIOR, SOURCE, TASK_AUTH_SHA, COLS, CELLS, KEY,
                         SLOTS, append, check, events, fingerprint, read, ready, save)


def verify_saved(candidate,result):
    import numpy as np
    from scipy.sparse import csr_matrix
    assert candidate
    raw = np.asarray(read(RAW)["full_4321"])
    corrected = np.asarray(candidate["full_corrected_4321"])
    err = np.asarray(candidate["component_error_bound_4321"])
    cols = np.array(COLS)
    keep = np.ones(4321,dtype=bool)
    keep[cols]=False
    assert np.array_equal(raw[keep].view(np.uint64),corrected[keep].view(np.uint64))
    assert np.all(err[keep]==0.) and np.array_equal((corrected-raw)[cols],candidate["correction"]["stored_delta_N"])
    with np.load(MATRIX,allow_pickle=False) as a:
        A = csr_matrix((a["ub_values"],a["ub_columns"],a["ub_rows"]),shape=tuple(a["ub_shape"]))
        b = a["u"]
        residual = a["eq"]@corrected-a["b"]
        assert np.array_equal(residual,result["original_equilibrium_residual"])
        eps = 32*np.finfo(float).eps
        audit = A@corrected-b+(abs(A)@err+eps*(abs(A)@abs(corrected)+abs(b)))
        assert abs(max(0.,max(audit))-result["max_original_row_excess"])<1.e-15
        low, high = a["lower"],a["upper"]
        bound_guard=err+eps*abs(corrected)
        fixed=(low==0.)&(high==0.)
        bound_guard[fixed]=0.
        assert max(0.,np.max(np.r_[low-corrected+bound_guard,corrected-high+bound_guard])) == result["max_original_variable_excess"]
        assert np.all(corrected[fixed]==0.) and np.all(corrected[2160:4320]==0.)


def main():
    ready("report")
    records = events()
    assert not any(r.get("kind")=="LP" for r in records)
    holds = [r for r in records if r["event"]=="fixed_correction_reserve"]
    assert len(holds)<=1
    candidate_path = HERE/"C-Z固定三列_补正向量与误差分项.json"
    result_path = HERE/"C-Z固定三列_完整格力与承力验收.json"
    candidate = read(candidate_path) if candidate_path.exists() else None
    result = read(result_path) if result_path.exists() else None
    passed = bool(result and result["passed"])
    states = [r for r in records if r["event"]=="fixed_correction_verdict"]
    assert len(states)==int(result is not None)
    for path,h in SOURCE.items():
        check(path,h)
    if candidate:
        saved, = [r for r in records if r["event"]=="fixed_correction_vector_saved"]
        assert candidate["correct_id"]==holds[0]["id"]
        assert saved["evidence"]==fingerprint(candidate_path)["sha256"]
    if result:
        assert states[0]["evidence"]==fingerprint(result_path)["sha256"]
        assert states[0]["id"]==holds[0]["id"] and states[0]["passed"]==passed
        verify_saved(candidate,result)
    first = ("**单次同键算术补正通过 C-Z 主算严格验收。**" if passed else
             "**单次同键算术补正未取得通过见证，F1 零载可行性仍未决。**")
    text = ["# Paraxis W0 · 51 组 F1 C-Z 固定三列算术补正", "",first,
            "",f"物理键为 {KEY}。输入为冻结归档未校正向量及原工作矩阵，原替代 LP 判退已完整保留。",
            "", "## 调用和固定分量", "",
            f"算术补正预占 **{len(holds)} 次**，新增 LP、重配载和新姿态 **0 次**。",
            f"仅允许写入左足零基格 {CELLS[0]}、{CELLS[1]}、{CELLS[2]} 对应的原列 {COLS[0]}、{COLS[1]}、{COLS[2]}。",
            "原 C／51 时钟从 45.8433344 秒接续，尾段由原监督器封账。",
            f"授权 SHA-256 为 {TASK_AUTH_SHA}。未校正向量 SHA-256 为 {SOURCE[RAW]}。",
            f"原工作矩阵 SHA-256 为 {SOURCE[MATRIX]}。"]
    if holds:
        text.append(f"本次算术调用标识为 {holds[0]['id']}。")
    if candidate:
        v = candidate["correction"]
        text.extend(["", "## 实际增量及误差", "",
                     "| 零基原列 | 浮点保存的实际增量（N） | 补正后保守误差幅值（N） |",
                     "|---:|---:|---:|",
                     *[f"| {c} | {z:+.12e} | {e:.12e} |" for c,z,e in
                       zip(COLS,v["stored_delta_N"],v["correction_component_bound_N"])],
                     "", "完整向量逐比特复核非基 4,318 个分量。源误差、舍入和逆扰动余项逐项保存在补正原量。",
                     "", "[补正向量和误差分项](C-Z固定三列_补正向量与误差分项.json)"])
    if result:
        margin = result["axis_capacity_lower_Nm"]
        m = min(range(len(margin)), key=margin.__getitem__)
        r = result["original_equilibrium_residual"]
        port = result["N16_part_force_check"]
        text.extend(["", "## 完整验收", "",
            "| 验收项 | 结果 |", "|---|---|",
            f"| 原六维平衡逐分量 | {r}（N、N·m） |",
            f"| 原 11,552 工作不等式最大保守超额 | {result['max_original_row_excess']:.12e} |",
            f"| 原 4,321 变量工作边界最大保守超额 | {result['max_original_variable_excess']:.12e} |",
            f"| 严格零坐标 | {result['strict_zero_variable_count']} 个精确零。右足逐格三向零力，四轮零力。 |",
            f"| 左足合正压力及保守区间 | {result['normal'][0]['nominal_N']:.12f} N，"
            f"[{result['normal'][0]['lower_N']:.12f}, {result['normal'][0]['upper_N']:.12f}] N |",
            f"| 峰值压力 | {result['peak_pressure_kPa']:.9f} kPa |",
            f"| 左足局部 CoP | {result['local_cop_m'][0]} m。四个 CoP 半空间保守余量 {result['weighted_cop_lower_Nm'][0]} N·m。 |",
            f"| 十二轴最小保守容量余量 | {margin[m]:.9f} N·m（{result['axis_names'][m]}） |",
            f"| O₁/O₂/F/E、杆端及支承 | 同帧完整扳手已归档。最大杆端残差 "
            f"{port['residual']['rod_force_N']:.3e} N、{port['residual']['rod_moment_Nm']:.3e} N·m。"
            f"最大支承残差 {port['support_N']:.3e} N、{port['support_Nm']:.3e} N·m。 |",
            "", f"原物理单边、压力和摩擦保守检查量为 {result['other_conservative_margins']}。"
            f"判退项为 {result['issues']}。", "",
            "[完整约束、十二轴及承力接口](C-Z固定三列_完整格力与承力验收.json)"])
    failures = [r["error"] for r in records if r["event"]=="fixed_correction_stop"]
    if failures:
        text.extend(["",f"停点记录为 {failures}。"])
    text.extend(["", "## 结论范围", "",
        "本结论限于归档 +16 mm F1、±51° 数学角窗、冻结模型及 C-Z 定姿零载工况。"
        "由分析 Agent 1 审核。D-Z、C-P、D-P 继续封存，独立零载复核与正载接续仍待授权。", "",
        "**数学总账 12,525／24,000 次，余 11,475 次，整机 0 晋级。**", "",
        "[持久流水](C-Z固定三列持久流水.jsonl) · [执行账](C-Z固定三列_执行账.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
        f.flush()
        os.fsync(f.fileno())
    save("C-Z固定三列_执行账.json",dict(physical_key=KEY,one_shot_reservation=holds,
        successful_C_Z_main_witness_pending_review=passed,prior_replacement_still_rejected=True,
        new_LP=0,round_total=12525,remaining=11475,independent_and_positive_slots_sealed=SLOTS,
        report_sha256=fingerprint(HERE/"联合审核报告.md")["sha256"],prior_ledger_fingerprint=fingerprint(PRIOR)))
    include={"fixed_entry.py","deliver.py","supervise.py","联合审核报告.md"}
    items={p.name:fingerprint(p) for p in HERE.iterdir() if p.is_file() and
           (p.name in include or p.name.startswith("C-Z固定三列_") and p.suffix==".json")}
    digest=save("交付指纹.json",items)
    append("fixed_correction_review_ready",evidence=digest,passed=passed)
    print("Closeout:",passed,len(holds),"round total 12525",digest)


if __name__=="__main__":
    main()