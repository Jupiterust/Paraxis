"""Close the single authorized slot and produce the review record."""
from gate import (AUTH, HERE, KEY, LOG, OLD_SLOT, REVIEWED, SEALED, SLOT, history, log,
                  obj, ready, reserve, sha, tape, write_json)


def main():
    ready()
    with reserve("review_close", "close", KEY):
        delta = history()
        booked = [r for r in delta if r["event"] == "reserve" and r.get("kind") == "LP"]
        if len(booked) > 1 or any(r["slot"] != SLOT for r in booked):
            raise PermissionError("unexpected replacement ledger state")
        lp = booked[0] if booked else {}
        terminal = [r for r in delta if r["event"] == "exit" and r["run"] == lp.get("run")]
        ok = [r for r in delta if r["event"] == "replacement_C_Z_pass"]
        assert len(ok) <= 1 and len(terminal) <= 1
        raw_p = HERE / "C-Z替代_求解原量.json"
        check_p = HERE / "C-Z替代_原约束及接口验收.json"
        reject_p = HERE / "C-Z替代_候选验收拒绝.json"
        raw = obj(raw_p) if raw_p.exists() else None
        check = obj(check_p) if check_p.exists() else None
        rejected = obj(reject_p) if reject_p.exists() else None
        diag_p = HERE / "C-Z替代_拒绝向量边界及承力诊断.json"
        diag = obj(diag_p) if diag_p.exists() else None
        if diag:
            record, = [r for r in delta if r["event"] == "replacement_same_vector_diagnostics"]
            assert record["evidence"] == sha(diag_p) and not diag["c_z_pass"]
        if ok:
            assert check["passed"] and ok[0]["evidence"] == sha(check_p)
        elapsed = sum(r["duration_ns"] for r in tape() if (r["pack"], r["sub"], r["event"]) ==
                      ("C", "51", "pack_end")) / 1e9
        total = 12524 + len(booked)
        introduction = ("**C-Z 主算取得同姿态零载见证。**" if ok else
                        "**C-Z 未取得完整零载见证，原问题保持未决。**")
        report = ["# Paraxis W0 · 51 组 C-Z 单次替代 LP 联合审核", "", introduction,
                  "", "归档物理键为 " + chr(96) + KEY + chr(96) + "。左足承重，右足逐格三向力为零，四轮零力。",
                  "本次只处理 C-Z。D-Z、C-P、D-P 及 49 组槽保持封存。", "",
                  "## 入口、原槽和调用账", "",
                  f"JP 授权 SHA-256 为 {AUTH}。原失败槽 {OLD_SLOT} 的预占和返回完整保留。",
                  f"新增 LP {len(booked)} 次。数学总账 **{total:,}／24,000 次**，余 **{24000-total:,} 次**。",
                  "C／51 带入 31.2784456 秒，关闭报告前累计 %.7f 秒。尾段由原监督器另行封账。" % elapsed]
        if lp:
            report.extend([f"替代槽为 {lp['id']}。采用 HiGHS DS，迭代硬上限 500，进程槽硬上限 25 秒。",
                           f"预占时传入 HiGHS 的剩余时限为 {lp['solver_time_limit_s']:.7f} 秒。"])
        if raw:
            report.extend(["", "## 求解器原量", "",
                           f"返回状态 {raw['status']}，迭代 {raw['iterations']} 次，回交迭代 {raw['crossover_iterations']} 次。",
                           raw["message"], "", "[求解器原量](C-Z替代_求解原量.json)"])
        if rejected:
            report.extend(["", "## 原约束拒绝", "", rejected["reason"],
                           "", "[候选验收拒绝](C-Z替代_候选验收拒绝.json)"])
        if check:
            normal = check["normal"]
            ports = check.get("N16_part_force_check")
            report.extend(["", "## 原格序完整验收", "",
                           f"原向量 4,321 维。修正使用三个法向列 {check['correction']['columns']}，仅做一次算术校正。",
                           f"左足合力 {normal[0]['nominal_N']:.12f} N，保守区间 "
                           f"[{normal[0]['lower_N']:.12f}, {normal[0]['upper_N']:.12f}] N。",
                           f"右足合力 {normal[1]['nominal_N']:.12f} N。四轮零力，最小离地保守界 "
                           f"{check['wheel_gap_lower_m']*1000:.9f} mm。",
                           f"足底峰压 {check['peak_pressure_kPa']:.9f} kPa，十二轴最小保守容量余量 "
                           f"{min(check['axis_capacity_lower_Nm']):.9f} N·m。",
                           f"原 11,552 条不等式、变量边界、法向、摩擦、CoP 以及浮基六维残差均有逐项验收数据。",
                           f"验收问题为 {check['issues']}。"])
            if ports:
                report.append(f"独立踝轴力矩差 {ports['max_effort_diff_Nm']:.3e} N·m，"
                              f"支承力与力矩闭合最大残差 {ports['support_N']:.3e} N 和 {ports['support_Nm']:.3e} N·m。"
                              "同帧 O1/O2/F/E、长杆两端及支承反力见验收 JSON。")
            report.extend(["", "[原约束与承力接口验收](C-Z替代_原约束及接口验收.json)"])
        if diag:
            item, = diag["offending_bounds"]
            ports = diag["N16_part_force_check"]
            report.extend(["", "## 严格验收阻断与同向量接口回代", "",
                f"唯一超限为左足原格序零基格 {item['zero_based_original_cell']}、原变量列 "
                f"{item['zero_based_original_column']} 的带内缩法向上界。校正名义值 {item['normal_N']:.15f} N，"
                f"上界 {item['bound_N']:.15f} N，传播保护量 {item['robust_roundoff_and_correction_N']:.9e} N。"
                f"保守超额 **{item['overrun_N']:.9e} N**，签批容差 **{diag['signed_tolerance_N']:.1e} N**。",
                f"该格对原物理压力上限仍有 {item['guarded_physical_pressure_slack_N']:.9e} N 保守余量。"
                f"原 LP 不等式最大保守超额 {diag['robust_original_inequality_overrun']:.9e}，在原签批容差内。",
                f"原六维平衡残差逐分量为 {check['original_equilibrium_residual']}，单位依次为 N 与 N·m。",
                f"同一已校正向量的 O1/O2/F/E、双杆两端及支承接口回代未增加判退项。"
                f"踝轴相差 {ports['max_effort_diff_Nm']:.3e} N·m，最大杆端残差 "
                f"{ports['residual']['rod_force_N']:.3e} N 和 {ports['residual']['rod_moment_Nm']:.3e} N·m，"
                f"最大支承残差 {ports['support_N']:.3e} N 和 {ports['support_Nm']:.3e} N·m。",
                "接口回代与上界定位仅使用已归档向量，不再校正或调用 LP。该结果未取得严格 C-Z 见证。",
                "", "[超限格与完整接口扳手](C-Z替代_拒绝向量边界及承力诊断.json)"])
        if not raw:
            report.extend(["", "未获得可持久化的求解器原量。以监督器终止、异常记录和已预占事实为准。"])
        report.extend(["", "本结论限于归档 +16 mm F1 孤立定姿、±51° 数学角窗和冻结质量、接触、容量。",
                       "待分析 Agent 1 审核，后续几何、静力槽及正载交接未放行。", "",
                       "[持久流水](C-Z替代LP持久流水.jsonl) · [替代槽计量账](C-Z替代_计量账.json) · [交付指纹](交付指纹.json)"])
        with (HERE / "联合审核报告.md").open("x", encoding="utf8", newline="\n") as f:
            f.write("\n".join(report) + "\n")
            f.flush()
            __import__("os").fsync(f.fileno())
        write_json("C-Z替代_计量账.json", dict(lps=len(booked), previous_round_total=12524, cumulative=total,
                   remaining=24000-total, historical_failed_id=OLD_SLOT, replacement_reservation=lp,
                   solver_exit=terminal, passed=bool(ok), seal=SEALED, prior_C_51_s=31.2784456,
                   elapsed_C_51_before_report_close_s=elapsed, predecessor_tape_sha256=sha(
                       REVIEWED / "C-Z化简补正持久流水.jsonl")))
        fixed = {"联合审核报告.md", "entry.py", "gate.py", "supervise.py", "deliver.py", "diagnose.py", "close_diagnostic.py", "执行时封存_deliver.py"}
        files = {p.name: dict(bytes=p.stat().st_size, sha256=sha(p)) for p in HERE.iterdir()
                 if p.is_file() and (p.name in fixed or (p.suffix == ".json" and p.name.startswith("C-Z替代_")))}
        man = write_json("交付指纹.json", files)
    log("replacement_review_ready", review_sha256=sha(HERE / "联合审核报告.md"), manifest_sha256=man)
    print(int(bool(ok)), total, man)


if __name__ == "__main__":
    main()