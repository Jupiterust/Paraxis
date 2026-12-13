"""Reconcile the single D-P call and close without starting a second evaluation."""
import json
from math import fsum,floor,ceil
from pathlib import Path
import re
from worker import HERE,KEY,SLOT,WORK_LOG,CLOCK_LOG,FROZEN_D_SHA,fp,obj,rows,save,sources


def recheck(raw,verdict):
    import numpy as np
    from scipy.sparse import csr_matrix

    matrix=HERE/"D-P_原矩阵与格序.npz"
    audit=HERE/"D-P_全部工作行与边界误差.npz"
    update=obj(HERE/"D-P_补正向量与误差.json")
    assert fp(matrix)["sha256"]==raw["D_matrix_sha256"]==verdict["D_P_work_matrix_sha256"]==update["D_matrix_sha256"]
    assert fp(audit)["sha256"]==verdict["work_constraint_error_sha256"]
    vector=np.asarray(update["full_4321"])
    band=np.asarray(update["component_error_4321"])
    assert len(vector)==len(band)==4321
    assert np.array_equal(vector,verdict["corrected_full_4321"])
    assert np.array_equal(vector[:-1],np.asarray(verdict["foot_grid_force_N"]).ravel())
    assert np.array_equal(band[:-1],np.asarray(verdict["component_guard_N"]).ravel())
    subset=np.ones(4321,dtype=bool)
    subset[update["correction"]["columns"]]=False
    x=np.asarray(raw["x"])
    assert np.array_equal(vector[subset].view(np.uint64),x[subset].view(np.uint64)) and np.all(band[subset]==0.)
    with np.load(matrix,allow_pickle=False) as m, np.load(audit,allow_pickle=False) as a:
        U=csr_matrix((m["ub_values"],m["ub_columns"],m["ub_rows"]),shape=tuple(m["ub_shape"]))
        assert U.shape==(11553,4321) and m["u"][-1]==.99999998
        lo,hi=m["lower"],m["upper"]
        fixed=(lo==0.)&(hi==0.)
        assert np.all(vector[fixed]==0.) and np.all(band[fixed]==0.)
        assert np.all(np.array(verdict["wheel_forces_N"])==0.)
        mat_res=m["eq"]@vector-m["b"]
        assert np.array_equal(mat_res,verdict["original_eq_residual"])
        eps=32*np.finfo(float).eps
        nominal=U@vector-m["u"]
        guard=abs(U)@band+eps*(abs(U)@abs(vector)+abs(m["u"]))
        assert np.array_equal(nominal+guard,a["row_excess_with_guard"])
        bguard=band+eps*abs(vector)
        bguard[fixed]=0.
        assert np.array_equal(lo-vector+bguard,a["lower_excess_with_guard"])
        assert np.array_equal(vector-hi+bguard,a["upper_excess_with_guard"])
        assert verdict["max_original_work_row_excess"]==max(0.,max(nominal+guard))
        assert verdict["max_original_work_variable_excess"]==max(0.,max(lo-vector+bguard),max(vector-hi+bguard))
    r=vector[2162:4320:3]
    ef=band[2162:4320:3]
    right=fsum(r)
    right_guard=fsum(ef)+32*np.finfo(float).eps*fsum(abs(r))
    assert verdict["right_normal_conservative_interval_N"]==[
        np.nextafter(right-right_guard,-np.inf),np.nextafter(right+right_guard,np.inf)]


def main():
    marks=sources()
    setup=obj(HERE/"D-P_入口核验.json")
    assert marks==setup["sources"]
    assert all(fp(HERE/("执行前封存_report.py" if p=="report.py" else p))==v for p,v in setup["script_fingerprints"].items())
    run=rows(WORK_LOG)
    stopwatch=rows(CLOCK_LOG)
    booked=[x for x in run if x["event"]=="reserve"]
    corrections=[x for x in run if x["event"]=="arithmetic_reserve"]
    assert len(booked)<=1 and len(corrections)<=1 and all(x["key"]==SLOT for x in booked)
    optional=lambda n:obj(HERE/n) if (HERE/n).exists() else None
    raw=optional("D-P_求解原量.json")
    timer=optional("D-P_外层监督回执.json")
    outcome=optional("D-P_完整正载验收.json")
    if raw:
        returned,=[r for r in run if r["event"]=="raw_return"]
        assert raw["call_id"]==returned["id"]==booked[0]["id"] and raw["physical_key"]==KEY
        assert fp(HERE/"D-P_求解原量.json")["sha256"]==returned["evidence"]
        assert raw["archived_physical_mechanics_sha256"]==FROZEN_D_SHA
    if timer:
        assert timer["actual_LP_reservations"]==len(booked)
        if timer["passed_deadline"]:
            assert timer["whole_tree_confirmation_ns"]<=timer["original_deadline_ns"]
            assert timer["job_after"]["active"]==0 and all(v==0 for v in timer["handles_at_confirmation"].values())
    if outcome:
        stored,=[r for r in run if r["event"]=="verdict"]
        assert fp(HERE/"D-P_完整正载验收.json")["sha256"]==stored["evidence"]
        assert outcome["raw_return_sha256"]==fp(HERE/"D-P_求解原量.json")["sha256"]
        recheck(raw,outcome)
    console=HERE/"D-P_原生控制台.txt"
    native_console=console.read_text(encoding="utf8") if console.exists() else ""
    no_cross_log=bool(re.search(r"^ *Status crossover:\s+not run\s*$",native_console,re.M))
    technical_stop=(raw is not None and outcome is None and "unsupported auxiliary type HighsDebugLevel" in native_console)
    if technical_stop:
        assert raw["strict_solver_gate"]["passed"] and len(raw["x"])==4321
        assert timer["passed_deadline"] and timer["worker_exit_code"]!=0 and not corrections
    passed=bool(outcome and outcome["right_positive"] and raw and raw["strict_solver_gate"]["passed"] and no_cross_log
                and timer and timer["passed_deadline"] and timer["worker_exit_code"]==0)
    interval=outcome["right_normal_conservative_interval_N"] if outcome else None
    total=12529+len(booked)
    text=["# Paraxis W0 · 51 组 F1 原预留 D-P 独立正载复核","",
          ("**D-P 取得独立可辨右足正载见证，提交分析 Agent 1 审核。**" if passed else
           "**D-P 已停点，尚未取得独立可辨右足正载见证。**"),"",
          f"物理键为 {KEY}。冻结 ±51° 数学角窗、+16 mm F1 姿态、足印和材料格序，"
          "以冻结 D 力学、世界原点平衡和原 0.99999998 N 工作查询上限独立求解。"
          "C-P 定姿 0.4 N 见证仅用于同键对照。",
          "", "## 原始返回和计量","",
          f"原预留 D-P 调用 **{len(booked)} 次 LP**，原算术校正 **{len(corrections)} 次**。"
          "关闭回交的 HiGHS IPM 限 500 次内点迭代，外层第 23 秒为提前终止点，第 25 秒为原截止。",
          f"数学总账 **{total:,}／24,000 次**，余额 **{24000-total:,} 次**。"]
    if booked:
        text.append(f"调用标识为 {booked[0]['id']}，归档原工作矩阵指纹为 {booked[0]['matrix_sha256']}。")
    if timer:
        text.append(f"进程树退出确认耗时 {timer['confirmation_elapsed_s']:.9f} 秒，"
                    f"外层通过为 {timer['passed_deadline']}，退出类型为 {timer['exit_kind']}。")
    if raw:
        stats=raw["native_counters"]
        text.extend([f"原生返回状态 {raw['status']}。内点 {stats['ipm_nit']} 次、回交 {stats['crossover_nit']} 次、"
                     f"单纯形 {stats['simplex_nit']} 次。原生控制台的未运行回交证据为 {no_cross_log}。",
                     raw["message"],"", "[求解器原量和必要计数](D-P_求解原量.json)"])
    if technical_stop:
        text.extend(["","## 归档故障停点","",
            "最优返回、必要原生计数和 4,321 维原向量均已完整归档，前端与原生零回交、纯内点入口判据通过。",
            "附加配置另存时，已验证 ObjSense 的序列化处理未覆盖另一个后端枚举 HighsDebugLevel。"
            "此异常发生在必要返回归档之后、原格力与承力验收之前。",
            "此次未启动算术校正或静力回验，右足总法向力保守下界保留为空。"
            "按失败即停的要求，没有再次启动 LP 或继续执行原验收。"])
    if outcome:
        lo,hi=interval
        left=outcome["normal"][0]
        axis=outcome["axis_capacity_lower_Nm"]
        k=min(range(len(axis)),key=axis.__getitem__)
        port=outcome["N16_part_force_check"]
        text.extend(["","## 原容差、载荷与承力","",
          f"- 右足法向力名义值 {outcome['normal'][1]['nominal_N']:.17g} N。"
          f"**{'已验收' if passed else '候选诊断'}保守下界为 {lo:.17g} N**，"
          f"向外取整区间为 **[{floor(lo*1e12)/1e12:.12f}, {ceil(hi*1e12)/1e12:.12f}] N**。"
          f"按下界判断至少 1.0 N 的结果为 {passed and lo>=1.0}。"
          f"左足名义法向力 {left['nominal_N']:.12f} N，四轮零力。",
          f"- 原六维平衡残差为 {outcome['original_eq_residual']}（N、N·m）。"
          f"全部 {outcome['original_row_count']} 条工作不等式及 {outcome['original_variable_count']} 个变量边界"
          f"最大保守超额分别为 {outcome['max_original_work_row_excess']:.9e}、"
          f"{outcome['max_original_work_variable_excess']:.9e}，原数值容差为 10⁻⁷。",
          f"- 峰压 {outcome['peak_pressure_kPa']:.9f} kPa，逐格单边、压力和摩擦余量见原结果。"
          f"两足最小加权 CoP 保守余量分别为 {min(outcome['weighted_cop_lower_Nm'][0]):.9f}、"
          f"{min(outcome['weighted_cop_lower_Nm'][1]):.9f} N·m。",
          f"- 十二轴最小容量保守余量 {axis[k]:.9f} N·m（{outcome['axis_names'][k]}）。"
          f"同帧 O₁/O₂/F/E、双杆两端及支承均回代。最大支承残差为 {port['support_N']:.3e} N、"
          f"{port['support_Nm']:.3e} N·m。原验收问题为 {outcome['issues']}。",
          "", "[完整正载验收和接口](D-P_完整正载验收.json) · [原工作行与边界逐项误差](D-P_全部工作行与边界误差.npz)"])
    elif raw:
        text.extend(["","本次未形成完整验收结果，右足保守下界在执行账中留空。"])
    for v in run:
        if v["event"] in ("certificate_stop","stop"):
            text.append(f"停点原因为 {v['reason']}。")
    for v in stopwatch:
        if v["event"]=="watchdog_stop":
            text.append(f"外层停点为 {v['error']}。")
    text.extend(["","本轮按单槽停在独立审核。完整同姿零载到正载的凸组合交接待验。",
                 "", "[调用账](D-P_调用账.json) · [外层监督回执](D-P_外层监督回执.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    save("D-P_调用账.json",dict(calls=len(booked),arithmetic_corrections=len(corrections),reserved=booked,passed=passed,
         right_accepted_lower_N=interval[0] if passed else None,candidate_right_interval_N=interval,
         cumulative=total,remaining=24000-total,slot="D-P",same_pose_convex_transfer_reviewed=False,independent_review_pending=True,
         technical_stop="auxiliary serialization: HighsDebugLevel" if technical_stop else None,
         static_certificate_started=bool(outcome or corrections),essential_return_complete=bool(raw and len(raw.get("x",[]))==4321),
         source_calls_rerun=0))
    manifest={p.name:fp(p) for p in HERE.iterdir() if p.is_file() and not p.name.endswith(".running")}
    save("交付指纹.json",manifest)
    assert all(fp(HERE/n)==v for n,v in manifest.items())
    print("D-P closeout",passed,total,"right interval",interval)


if __name__=="__main__":
    main()