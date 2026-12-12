"""Close D-Z using original return and witness, with no LP or correction."""
import os

from run_dz import HERE,KEY,PRIOR,SEALED,SLOT,fingerprint,history,log,read,ready,save


def review_vector(v):
    import numpy as np
    from scipy.sparse import csr_matrix
    vector=np.asarray(v["corrected_full_4321"])
    band=np.r_[np.asarray(v["component_guard_N"]).ravel(),0.]
    with np.load(HERE/"D-Z_LP矩阵与格序.npz",allow_pickle=False) as data:
        M=csr_matrix((data["ub_values"],data["ub_columns"],data["ub_rows"]),shape=tuple(data["ub_shape"]))
        lo,hi=data["lower"],data["upper"]
        fix=(lo==0.)&(hi==0.)
        assert vector.shape==(4321,) and np.all(vector[fix]==0.) and np.all(band[fix]==0.)
        assert np.array_equal(data["eq"]@vector-data["b"],v["original_eq_residual"])
        eps=32*np.finfo(float).eps
        rhs=data["u"]
        rows=M@vector-rhs+(abs(M)@band+eps*(abs(M)@abs(vector)+abs(rhs)))
        edge=band+eps*abs(vector)
        edge[fix]=0.
        assert v["max_original_work_variable_excess"]==max(0.,np.max(np.r_[lo-vector+edge,vector-hi+edge]))
        assert v["max_original_work_row_excess"]==max(0.,np.max(rows))


def main():
    ready()
    events=history()
    booked=[r for r in events if r["event"]=="reserve" and r.get("kind")=="LP"]
    assert len(booked)<=1 and all(r["key"]==SLOT for r in booked)
    raw_p=HERE/"D-Z_求解原量.json"
    ver_p=HERE/"D-Z_完整零载验收.json"
    raw=read(raw_p) if raw_p.exists() else None
    verdict=read(ver_p) if ver_p.exists() else None
    passed=bool(verdict and verdict["passed"])
    if raw:
        state,=[r for r in events if r["event"]=="D_Z_raw"]
        assert state["evidence"]==fingerprint(raw_p)["sha256"] and raw["solve_id"]==booked[0]["id"]
    if verdict:
        state,=[r for r in events if r["event"]=="D_Z_verdict"]
        assert state["evidence"]==fingerprint(ver_p)["sha256"] and state["passed"]==passed
        review_vector(verdict)
    crossover_stop=bool(raw and raw["crossover_iterations"]>500)
    if crossover_stop:
        assert not passed and verdict is None and raw["success"] and len(raw["x"])==4321
    total=12525+len(booked)
    conclusion=("**D-Z 独立定姿零载复核通过，提交分析 Agent 1 审核。**" if passed else
                "**D-Z 独立定姿零载复核未取得严格通过见证，停在分析 Agent 1 审核。**")
    text=["# Paraxis W0 · 51 组 +16 mm F1 的 D-Z 独立零载复核","",conclusion,"",
          f"物理键为 {KEY}。LP 使用冻结 D 独立力学矩阵、世界原点平衡行及原材料格序。"
          "C-Z 已通过的格力未用于 D-Z 求解输入。","", "## 调用账及原始返回","",
          f"原预留 D-Z 槽使用 **{len(booked)} 次 LP**，新增姿态 **0 个**。总账 **{total:,}／24,000 次**，余 **{24000-total:,} 次**。",
          "D／51 从原累计 2.3343738 秒接续，监督器对实案进程施加 25 秒上限。"]
    if booked:
        t=booked[0]
        text.append(f"调用标识 {t['id']}，HiGHS IPM，最多 500 次迭代，实际传入时限 {t['solver_time_limit_s']:.9f} 秒。")
    if raw:
        text.extend([f"HiGHS 状态 {raw['status']}，IPM 迭代 {raw['iterations']} 次，回交迭代 {raw['crossover_iterations']} 次。",
                     raw["message"],"", "[原始求解返回](D-Z_求解原量.json)"])
    if crossover_stop:
        text.extend(["","## 迭代关口停点","",
            f"求解器状态虽为最优，回交迭代 **{raw['crossover_iterations']} 次**超过原入口 **500 次**的验收上限。"
            "传入 HiGHS 的 maxiter=500 约束了内点迭代，原入口在返回后单独核验回交次数，本次回交没有在 500 次处中止。",
            "完整 4,321 维原始返回已单独归档。该返回未获放行，未进入原六维、格力、容量或承力接口验收，也未执行算术校正。",
            "既有 C-Z 主算通过记录继续有效。D-Z 的严格独立见证缺失，后续正载槽保持封存。"])
    if verdict:
        m=verdict["axis_capacity_lower_Nm"]
        i=min(range(len(m)),key=m.__getitem__)
        a=verdict["N16_part_force_check"]
        normal=verdict["normal"][0]
        text.extend(["","## 原零载约束及承力接口","",
            f"- 左足正压力 {normal['nominal_N']:.12f} N，保守区间 [{normal['lower_N']:.12f}, {normal['upper_N']:.12f}] N。"
            f"右足逐格三向零力，四轮零力。轮组最小离地保守界 {verdict['wheel_gap_lower_m']*1000:.9f} mm。",
            f"- 原六维平衡逐分量为 {verdict['original_eq_residual']}，单位为 N、N·m。"
            f"原工作不等式和边界最大保守超额分别为 {verdict['max_original_work_row_excess']:.9e}、"
            f"{verdict['max_original_work_variable_excess']:.9e}。原严格零分量共 {verdict['strict_zero_variable_count']} 个。",
            f"- 峰压 {verdict['peak_pressure_kPa']:.9f} kPa，CoP 半空间余量为 "
            f"{verdict['weighted_cop_lower_Nm'][0]} N·m。十二轴最小保守容量余量 {m[i]:.9f} N·m，"
            f"控制轴为 {verdict['axis_names'][i]}。与 C-Z 的同键十二轴最大差值 {verdict['C_Z_max_torque_difference_Nm']:.9e} N·m。",
            f"- O₁/O₂/F/E、双杆两端及支承同帧扳手均已保存。最大支承闭合残差 "
            f"{a['support_N']:.3e} N、{a['support_Nm']:.3e} N·m。判退项为 {verdict['issues']}。",
            "", "[完整零载向量、误差和承力接口](D-Z_完整零载验收.json)"])
    stops=[r["reason"] for r in events if r["event"]=="D_Z_stop"]
    if stops:
        text.extend(["",f"原容差验收停点为 {stops}。"])
    text.extend(["","证据范围限于 F1 孤立定姿的数学零载验证。C-P、D-P 及 49 组继续封存。",
                 "", "[计量账](D-Z_调用账.json) · [持久流水](D-Z原预留槽持久流水.jsonl)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
        f.flush()
        os.fsync(f.fileno())
    window=[r for r in events if r["event"]=="exit" and r["run"] in {b["run"] for b in booked}]
    save("D-Z_调用账.json",dict(used=len(booked),reported_as_passed=passed,round_total=total,
         remaining=24000-total,booked_slots=booked,execution_exit=window,physical_key=KEY,prior_tape=fingerprint(PRIOR),
         closed_slots=SEALED,independent_review_pending=True,
         iteration_gate=dict(passed=bool(raw and raw["iterations"]<=500 and raw["crossover_iterations"]<=500),
                             ipm=raw["iterations"] if raw else None,crossover=raw["crossover_iterations"] if raw else None,
                             limit=500,solver_optimal=bool(raw and raw["success"])),
         arithmetic_corrections=int(verdict is not None),strict_witness_acquired=passed))
    included={"run_dz.py","supervise.py","deliver.py","联合审核报告.md","D-Z_JP本轮授权摘录.md","执行前封存_deliver.py"}
    content={p.name:fingerprint(p) for p in HERE.iterdir() if p.is_file() and
             (p.name in included or p.name.startswith("D-Z_") and p.suffix in (".json",".npz"))}
    out=save("交付指纹.json",content)
    log("D_Z_review_ready",passed=passed,evidence=out)
    print("Closeout",passed,total,out)


if __name__=="__main__":
    main()