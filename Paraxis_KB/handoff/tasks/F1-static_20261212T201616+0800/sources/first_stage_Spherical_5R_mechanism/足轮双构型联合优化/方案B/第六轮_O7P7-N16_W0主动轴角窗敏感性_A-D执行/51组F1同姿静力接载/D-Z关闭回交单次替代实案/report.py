"""Close from preserved actual returns only; does not import a solver."""
from pathlib import Path
from worker import (HERE,ARCH,OLD,KEY,WORK_LOG,CLOCK_LOG,OLD_MATRIX_SHA,fp,obj,rows,save,sources)


def main():
    sources()
    run_rows=rows(WORK_LOG)
    clock=rows(CLOCK_LOG)
    starts=[r for r in run_rows if r["event"]=="reserve"]
    assert len(starts)<=1
    archives=dict(clock="替代D-Z_外层监督回执.json",raw="替代D-Z_求解原量.json",cert="替代D-Z_完整零载验收.json")
    parts={k:obj(HERE/v) if (HERE/v).exists() else None for k,v in archives.items()}
    c,raw,cert=(parts[k] for k in ("clock","raw","cert"))
    recovered_path=HERE/"替代D-Z_求解原量_恢复前缀.json"
    recovered=obj(recovered_path) if recovered_path.exists() else None
    if recovered:
        assert raw is None and cert is None
        partial=HERE/recovered["partial_raw_file"]
        assert fp(partial)==recovered["partial_raw_fingerprint"]
        assert recovered["SciPy_return_prefix"]["call_id"]==starts[0]["id"]
        assert not recovered["dedicated_zero_crossover_gate_was_reached"]
    if raw:
        r,=[a for a in run_rows if a["event"]=="raw_return"]
        assert r["evidence"]==fp(HERE/archives["raw"])["sha256"]
        assert starts[0]["id"]==raw["call_id"] and raw["physical_key"]==KEY and raw["D_matrix_sha256"]==OLD_MATRIX_SHA
    if cert:
        r,=[a for a in run_rows if a["event"]=="verdict"]
        assert r["evidence"]==fp(HERE/archives["cert"])["sha256"]
        assert cert["call_id"]==raw["call_id"] and cert["raw_return_sha256"]==fp(HERE/archives["raw"])["sha256"]
    console=HERE/"替代D-Z_原生控制台.txt"
    message=console.read_text(encoding="utf-8",errors="replace") if console.exists() else ""
    crossover_not_run="status crossover:" in message.lower() and "not run" in message.lower() and "running crossover" not in message.lower()
    passed=bool(c and c["passed_deadline"] and c["worker_exit_code"]==0 and cert and cert["passed"] and crossover_not_run)
    if c and c["passed_deadline"]:
        cutoff,=[r for r in clock if r["event"]=="clock_start"]
        end,=[r for r in clock if r["event"]=="whole_tree_exit"]
        assert cutoff["request_at_ns"]-cutoff["monotonic_ns"]==23_000_000_000
        assert cutoff["original_deadline_ns"]-cutoff["monotonic_ns"]==25_000_000_000
        assert end["monotonic_ns"]==c["whole_tree_confirmation_ns"]<=cutoff["original_deadline_ns"]
        assert end["job"]["active"]==0 and all(v==0 for v in end["handles"].values())
    total=12526+len(starts)
    text=["# Paraxis W0 · +16 mm F1 的替代 D-Z 独立零载复核","",
          ("**关闭回交的替代 D-Z 通过原严格零载验收，提交分析 Agent 1 独立审核。**" if passed else
           "**关闭回交的替代 D-Z 未取得放行见证，已停点并提交分析 Agent 1 审核。**"),"",
          f"物理键为 {KEY}。使用冻结独立 D 力学矩阵及原世界原点平衡行。原 D-Z 超限判退及 C-Z 主算通过分别保留。",
          "", "## 调用与原生返回", "",
          f"替代槽使用 **{len(starts)} 次 LP**。数学总账 **{total:,}／24,000 次**，余额 **{24000-total:,} 次**。",
          "实案从起点锁定第 23 秒为提前终止请求点，第 25 秒为原截止。"]
    if starts:
        text.append(f"调用标识 {starts[0]['id']}。求解使用 HiGHS IPM 和 run_crossover=off，最多 500 次内点迭代。")
    if c:
        text.append(f"外层退出类型为 {c['exit_kind']}，工作进程返回码 {c['worker_exit_code']}。"
                    f"全树确认时刻距起点 {c['confirmation_elapsed_s']:.9f} 秒，距原截止余量 {c['remaining_at_confirmation_s']:.9f} 秒。"
                    f"外层时钟判定为 {c['passed_deadline']}。")
    if raw:
        native=raw["native_options_and_counters"]["fields"]
        text.extend([f"HiGHS 状态 {raw['status']}。底层计数为内点 {native['ipm_nit']} 次、回交 {native['crossover_nit']} 次、"
                    f"单纯形 {native['simplex_nit']} 次。原生控制台明确记录回交未运行的证据状态为 {crossover_not_run}。",
                    raw["message"],"", "[原始求解返回](替代D-Z_求解原量.json)"])
    if recovered:
        prefix=recovered["SciPy_return_prefix"]
        text.extend(["", "## 技术停点与原量恢复", "",
            f"HiGHS 最优返回的已落盘前缀包含 {len(prefix['x'])} 个完整变量及原残差和边际量。"
            f"SciPy 返回卡记内点 {prefix['iterations']} 次、回交 {prefix['crossover_iterations']} 次，"
            "原生控制台独立记录回交未运行。",
            "入口在保存附加原生选项时尝试序列化 ObjSense 枚举，临时原量文件写到该枚举时中断。"
            "直接捕获的底层计数字典未落盘，执行入口未到达专用零回交门槛，也未进入原格力、平衡、容量及承力接口验收。",
            "保留原临时文件，以其完整前缀另存可读原量。恢复工作未启动 LP 或算术校正。",
            "", "[恢复的求解原量](替代D-Z_求解原量_恢复前缀.json) · [未改动的临时原量](替代D-Z_求解原量.json.writing)"])
    if cert:
        axis=cert["axis_capacity_lower_Nm"]
        k=min(range(len(axis)),key=axis.__getitem__)
        n=cert["normal"][0]
        port=cert["N16_part_force_check"]
        text.extend(["","## 原容差验收","",
            f"- 左足法向合力 {n['nominal_N']:.12f} N，保守区间 [{n['lower_N']:.12f}, {n['upper_N']:.12f}] N。"
            f"右足逐格三向零力，四轮零力。{cert['strict_zero_variable_count']} 个原严格零变量为精确零。",
            f"- 原六维平衡残差为 {cert['original_eq_residual']}（N、N·m）。对 {cert['original_row_count']} 条工作不等式和 "
            f"{cert['original_variable_count']} 个变量工作边界的最大保守超额分别为 {cert['max_original_work_row_excess']:.9e} "
            f"和 {cert['max_original_work_variable_excess']:.9e}，签批容差为 10⁻⁷。",
            f"- 峰压 {cert['peak_pressure_kPa']:.9f} kPa。十二轴最小容量保守余量 {axis[k]:.9f} N·m，控制轴为 "
            f"{cert['axis_names'][k]}。对 C-Z 同帧已验扭矩的最大差值为 {cert['C_Z_max_torque_difference_Nm']:.9e} N·m。",
            f"- 压力、摩擦和加权 CoP 保守量见原量。同帧 O₁/O₂/F/E、两根长杆两端及支承接口已回验。"
            f"最大支承残差为 {port['support_N']:.3e} N、{port['support_Nm']:.3e} N·m。",
            f"- 原容差验收的判退项为 {cert['issues']}。仅使用原入口至多一次算术校正。",
            "", "[完整格力、容量及承力证据](替代D-Z_完整零载验收.json)"])
    for r in run_rows:
        if r["event"]=="certificate_stop":
            text.append(f"原容差停点记录为 {r['reason']}。")
    for r in clock:
        if r["event"]=="watchdog_stop":
            text.append(f"外层停点记录为 {r['error']}。")
    text.extend(["","结论限于归档 F1 定姿零载。C-P、D-P 继续封存。", "",
        "[执行账](替代D-Z_调用账.json) · [原生控制台](替代D-Z_原生控制台.txt) · [外层监督回执](替代D-Z_外层监督回执.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    save("替代D-Z_调用账.json",dict(calls=len(starts),reserved=starts,passed=passed,round_total=total,
         remaining=24000-total,run_crossover="off",native_control_log_proves_no_crossover=crossover_not_run,
         recovered_raw_prefix_sha256=fp(recovered_path)["sha256"] if recovered else None,
         original_certificate_started=bool(cert),recovery_additional_LP=0,
         sealed=["C-P","D-P"],previous_D_Z_preserved=True,prior_ledger_hash=fp(OLD/"D-Z原预留槽持久流水.jsonl")))
    manifest={p.name:fp(p) for p in HERE.iterdir() if p.is_file() and not p.name.endswith(".running")}
    save("交付指纹.json",manifest)
    assert all(fp(HERE/name)==value for name,value in manifest.items())
    print("D-Z closeout",passed,"round total",total,"files",len(manifest))


if __name__=="__main__":
    main()