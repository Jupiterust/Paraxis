"""Close the single C-P call using only saved results, no solve or correction."""
from worker import HERE,KEY,SLOT,WORK_LOG,CLOCK_LOG,fp,obj,rows,save,sources


def main():
    sources()
    launch=rows(WORK_LOG)
    timers=rows(CLOCK_LOG)
    booked=[r for r in launch if r["event"]=="reserve"]
    assert len(booked)<=1 and all(r["key"]==SLOT for r in booked)
    paths=dict(raw="C-P_求解原量.json",timer="C-P_外层监督回执.json",cert="C-P_完整正载验收.json")
    data={k:obj(HERE/n) if (HERE/n).exists() else None for k,n in paths.items()}
    r,c,x=data["raw"],data["timer"],data["cert"]
    if c:
        assert c["actual_LP_reservations"]==len(booked)
        if c["passed_deadline"]:
            assert c["whole_tree_confirmation_ns"]<=c["original_deadline_ns"]
            assert c["job_after"]["active"]==0 and all(v==0 for v in c["handles_at_confirmation"].values())
    if r:
        raw,=[line for line in launch if line["event"]=="solver_raw"]
        assert fp(HERE/paths["raw"])["sha256"]==raw["evidence"] and r["call_id"]==booked[0]["id"]
        assert r["physical_key"]==KEY
    if x:
        verdict,=[line for line in launch if line["event"]=="verdict"]
        assert fp(HERE/paths["cert"])["sha256"]==verdict["evidence"] and x["call_id"]==booked[0]["id"]
        verify_certificate(x)
    passed=bool(x and x["passed"] and x["right_load_proved_positive"] and c and c["passed_deadline"] and c["worker_exit_code"]==0)
    lower=x["normal"][1]["lower_N"] if x else None
    at_least=bool(passed and lower>=1.0)
    headline=("**C-P 取得可辨右足正载主算见证，提交分析 Agent 1 独立审核。**" if passed else
              "**C-P 停在本槽，尚未取得可辨右足正载见证。**")
    total=12527+len(booked)
    report=["# Paraxis W0 · 51 组 F1 原预留 C-P 正载查询","",headline,"",
         f"物理键为 {KEY}。C-Z 主算及 D-Z 同键独立零载结果按已通过记录引用。"
         "采用同一姿态、足印、原 C 材料格序和原 P 工作矩阵。",
         "查询名义上限 1.0 N，沿用冻结的 2×10⁻⁸ N 内缩预留。",
         "", "## LP 调用及外层时钟","",
         f"HiGHS DS 实际预占 **{len(booked)} 次**，内层最多 500 次迭代，外层上限 25 秒。"
         f"数学总账 **{total:,}／24,000 次**，余 **{24000-total:,} 次**。"]
    if booked:
        report.append(f"调用标识 {booked[0]['id']}。完整 P 矩阵及材料格序已保存。"
                      f"传入求解器的时限为 {booked[0]['solver_time_limit_s']:.9f} 秒。")
    if c:
        report.append(f"外层进程树退出类型为 {c['exit_kind']}，全树确认用时 "
                      f"{c['confirmation_elapsed_s']:.9f} 秒，时限验收为 {c['passed_deadline']}。")
    if r:
        report.extend(["", f"HiGHS 状态为 {r['status']}，迭代 **{r['iterations']} 次**。{r['message']}",
             ("已保存原 4,321 维向量。" if "x" in r else
              "**求解器未返回候选格力，右足保守下界无从计算。**"),
             "", "[求解器原量](C-P_求解原量.json)"])
    if x:
        rb=x["normal"][1]
        limit=min(x["axis_capacity_lower_Nm"])
        axis=x["axis_names"][x["axis_capacity_lower_Nm"].index(limit)]
        f=x["N16_part_force_check"]
        report.extend(["","## 原容差及接载等级","",
            f"- 右足总法向力名义值 {rb['nominal_N']:.15f} N，保守区间 "
            f"[{rb['lower_N']:.15f}, {rb['upper_N']:.15f}] N。可辨正载通过为 {passed}，"
            f"可报告至少 1.0 N 为 {at_least}。",
            f"- 左足名义法向力 {x['normal'][0]['nominal_N']:.12f} N，四轮零力。"
            f"六维平衡残差 {x['original_balance_residual']}（N、N·m）。",
            f"- {x['work_inequalities']} 条工作不等式和 {x['work_variable_count']} 个工作变量边界的最大保守超额分别为 "
            f"{x['max_work_row_excess']:.9e} 和 {x['max_work_bound_excess']:.9e}。"
            f"峰压 {x['peak_pressure_kPa']:.9f} kPa，原压力、摩擦、CoP 误差界已存。",
            f"- 十二轴最小保守容量余量 {limit:.9f} N·m，控制轴 {axis}。"
            f"同帧承力接口最大支承力／力矩残差 {f['support_N']:.3e} N／{f['support_Nm']:.3e} N·m。"
            f"原容差判退项为 {x['issues']}。",
            "", "[完整格力、容量及承力接口](C-P_完整正载验收.json) · [原矩阵逐项约束误差](C-P_逐项约束误差.npz)"])
    for line in launch:
        if line["event"]=="stop":
            report.append(f"停点关口为 {line['reason']}。")
    for line in timers:
        if line["event"]=="watchdog_stop":
            report.append(f"计时停点为 {line['error']}。")
    report.extend(["","本次结论限于 C-P 原预留槽及 F1 孤立定姿。D-P 继续封存。同姿完整载荷交接仍须规定见证齐备。",
                  "", "[调用账](C-P_调用账.json) · [外层回执](C-P_外层监督回执.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as out:
        out.write("\n".join(report)+"\n")
    save("C-P_调用账.json",dict(physical_key=KEY,used=len(booked),reserved=booked,
         solver_status=r["status"] if r else None,solver_iterations=r["iterations"] if r else None,
         has_raw_vector=bool(r and "x" in r),arithmetic_attempts=sum(a["event"]=="arithmetic_reserve" for a in launch),
         right_accepted_lower_N=lower if passed else None,candidate_diagnostic_lower_N=lower,
         strict_positive_pass=passed,at_least_1_N=at_least,total=total,remaining=24000-total,
         sealed=["D-P"],C_Z_and_D_Z_preserved=True))
    manifest={p.name:fp(p) for p in HERE.iterdir() if p.is_file() and not p.name.endswith(".running")}
    save("交付指纹.json",manifest)
    assert all(fp(HERE/name)==mark for name,mark in manifest.items())
    print("C-P closeout",passed,total,"right certified lower",lower if passed else None)


def verify_certificate(x):
    import numpy as np
    p=HERE/"C-P_逐项约束误差.npz"
    assert fp(p)["sha256"]==x["full_error_audit_sha256"]
    with np.load(p,allow_pickle=False) as a:
        rows=a["guarded_work_row"]
        low=a["work_lower_slack"]
        high=a["work_upper_slack"]
        assert len(rows)==11553 and len(low)==len(high)==4321
        assert max(0.,max(rows))==x["max_work_row_excess"]
        assert max(0.,max(-low),max(-high))==x["max_work_bound_excess"]
        assert np.array_equal(a["material_cell_force"],x["foot_grid_force_N"])


if __name__=="__main__":
    main()