"""Close from immutable original/returned data only."""
from worker import HERE,KEY,SLOT,WORK_LOG,CLOCK_LOG,ORIGINAL_MATRIX,fp,obj,rows,save,sources


def close():
    sources()
    logs=rows(WORK_LOG)
    clock=rows(CLOCK_LOG)
    plans=[r for r in logs if r["event"]=="reserve"]
    assert len(plans)<=1 and all(r["key"]==SLOT for r in plans)
    attempts=[r for r in logs if r["event"]=="arithmetic_reserve"]
    assert len(attempts)<=1
    read=lambda s:obj(HERE/s) if (HERE/s).exists() else None
    raw=read("替代C-P_求解原量.json")
    verdict=read("替代C-P_完整正载验收.json")
    timer=read("替代C-P_外层监督回执.json")
    vector=read("替代C-P_原格序未校正向量.json")
    update=read("替代C-P_补正向量与误差.json")
    if raw:
        log,=[r for r in logs if r["event"]=="solver_raw"]
        assert raw["id"]==log["id"]==plans[0]["id"] and raw["physical_key"]==KEY
        assert fp(HERE/"替代C-P_求解原量.json")["sha256"]==log["evidence"]
    if timer:
        assert timer["actual_LP_reservations"]==len(plans)
        if timer["passed_deadline"]:
            assert timer["whole_tree_confirmation_ns"]<=timer["original_deadline_ns"]
            assert timer["job_after"]["active"]==0 and all(v==0 for v in timer["handles_at_confirmation"].values())
    if verdict:
        log,=[r for r in logs if r["event"]=="verdict"]
        assert fp(HERE/"替代C-P_完整正载验收.json")["sha256"]==log["evidence"]
        check_again(raw,vector,update,verdict)
    passed=bool(verdict and verdict["right_load_proved_positive"] and timer and timer["passed_deadline"] and timer["worker_exit_code"]==0)
    right=verdict["normal"][1] if verdict else None
    atleast=bool(passed and right["lower_N"]>=1.)
    total=12528+len(plans)
    text=["# Paraxis W0 · +16 mm F1 双足法向化简单次替代 C-P","",
         ("**替代 C-P 取得可辨右足正载主算见证，提交分析 Agent 1 独立审核。**" if passed else
          "**替代 C-P 已停点，未取得通过的右足正载主算见证。**"),"",
         f"物理键为 {KEY}。固定原足印和材料格序。1,393 维法向限制保留两足 696＋696 个有效法向格力以及原容量余量变量。"
         "3 条有效平衡行、33 条内部约束和原上下界与审核输入一致。",
         "沿用名义 1.0 N 及原 0.99999998 N 工作查询上限。",
         "", "## 调用账与求解器返回","",
         f"HiGHS DS 使用 **{len(plans)} 次 LP**，迭代上限 500，外层截止 25 秒。"
         f"数学总账 **{total:,}／24,000 次**，余 **{24000-total:,} 次**。"]
    if plans:
        p=plans[0]
        text.append(f"替代调用标识 {p['id']}，关联原 C-P 停点标识 {p['replaces']}。"
                    f"原工作矩阵 SHA-256 为 {p['original_work_matrix_sha256']}。")
    if timer:
        text.append(f"进程树在 {timer['confirmation_elapsed_s']:.9f} 秒确认退出，"
                    f"外层时限判定为 {timer['passed_deadline']}，退出类型为 {timer['exit_kind']}。")
    if raw:
        text.extend([f"HiGHS 状态 {raw['status']}，迭代 **{raw['iterations']} 次**。{raw['message']}",
                     "", "[求解器原量](替代C-P_求解原量.json)"])
    if verdict:
        e=verdict["work_check"]
        t=verdict["axis_capacity_lower_Nm"]
        ix=min(range(len(t)),key=t.__getitem__)
        ports=verdict["N16_part_force_check"]
        text.extend(["","## 右足法向区间与完整原约束","",
            f"- {'已验收' if passed else '候选诊断'}的右足总法向力名义值 {right['nominal_N']:.17g} N，"
            f"保守区间 **[{right['lower_N']:.17g}, {right['upper_N']:.17g}] N**。"
            f"判定可辨正载为 {passed}，判定至少 1.0 N 为 {atleast}。",
            f"- 左足法向合力 {verdict['normal'][0]['nominal_N']:.12f} N，四轮零力。原六维残差{e['eq_residual']}（N、N·m）。",
            f"- {e['original_inequality_count']} 条原不等式，最大保守超额 {e['guarded_inequality_excess']:.9e}，"
            f"最紧零基行为 {verdict['worst_work_row_0']}。{e['original_variable_count']} 个变量边界，"
            f"最大保守超额 {e['guarded_variable_excess']:.9e}。原验收容差为 10⁻⁷。",
            f"- 峰压 {verdict['peak_pressure_kPa']:.9f} kPa，左右 CoP 半空间误差逐项归档。"
            f"十二轴最小保守余量 {t[ix]:.9f} N·m（{verdict['axis_names'][ix]}）。",
            f"- 同帧 O₁/O₂/F/E、杆端和支承接口均完成回代。最大支承残差 {ports['support_N']:.3e} N、"
            f"{ports['support_Nm']:.3e} N·m。判退项为 {verdict['issues']}。",
            "", "[完整格力与接口](替代C-P_完整正载验收.json) · [原工作约束逐项误差](替代C-P_原矩阵逐项误差.npz)"])
    elif raw and "x" not in raw:
        text.extend(["","求解器未返回候选格力，右足保守区间保持为空。"])
    local=read("替代C-P_工作上界超限定位.json")
    if local:
        text.extend(["", "## 判退定位", "",
            "仅下列两个左足法向工作上界超限。原物理承压界仍有余量，这些上界的内缩和验收容差继续有效。",
            "", "| 零基原列 | 左足格 | 保守工作上界超额（N） |",
            "|---:|---:|---:|",
            *[f"| {v['column_0']} | {v['left_grid_0']} | {v['conservative_work_overrun_N']:.12e} |"
              for v in local["upper_bound_excesses"]], "",
            "[超限格、工作界和误差分项](替代C-P_工作上界超限定位.json)"])
    for line in logs:
        if line["event"]=="stop":
            text.append(f"停点为 {line['reason']}。")
    for line in clock:
        if line["event"]=="watchdog_stop":
            text.append(f"计时停点为 {line['error']}。")
    text.extend(["",f"原规则算术校正预占 **{len(attempts)} 次**。原 C-P 判退及两份同姿零载见证继续保留。"
           "本轮仅为法向子域。若原容差见证缺失，原问题正载可行性仍未决。D-P 继续封存。",
           "", "[调用账](替代C-P_调用账.json) · [外层监督回执](替代C-P_外层监督回执.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    save("替代C-P_调用账.json",dict(physical_key=KEY,single_replacement_calls=len(plans),reserved=plans,
         arithmetic_attempts=len(attempts),c_p_positive_pass=passed,at_least_1_N=atleast,
         right_accepted_interval_N=[right["lower_N"],right["upper_N"]] if passed else None,
         right_candidate_interval_N=[right["lower_N"],right["upper_N"]] if right else None,
         cumulative=total,remaining=24000-total,old_C_P_failure_preserved=True,sealed=["D-P"]))
    manifest={p.name:fp(p) for p in HERE.iterdir() if p.is_file() and not p.name.endswith(".running")}
    save("交付指纹.json",manifest)
    assert all(fp(HERE/n)==v for n,v in manifest.items())
    print("C-P normal replacement handoff",passed,total,"candidate right",right)


def check_again(raw,vector,update,verdict):
    import numpy as np
    from scipy.sparse import csr_matrix
    assert vector["raw_sha256"]==fp(HERE/"替代C-P_求解原量.json")["sha256"]
    assert update["full_raw_sha256"]==fp(HERE/"替代C-P_原格序未校正向量.json")["sha256"]
    raw_full=np.asarray(vector["full_4321"])
    fixed=np.asarray(update["full_4321"])
    band=np.asarray(update["component_guard"])
    assert np.array_equal(fixed[:-1],np.array(verdict["foot_grid_force_N"]).ravel())
    assert np.array_equal(band[:-1],np.array(verdict["component_guard_N"]).ravel())
    with np.load(HERE/"替代C-P_1393维冻结矩阵.npz",allow_pickle=False) as red:
        assert np.array_equal(raw_full[red["original_columns"]],raw["x"])
    with np.load(ORIGINAL_MATRIX,allow_pickle=False) as mat:
        pred=csr_matrix((mat["ub_values"],mat["ub_columns"],mat["ub_rows"]),shape=tuple(mat["ub_shape"]))
        eq=mat["eq"]@fixed-mat["b"]
        assert np.array_equal(eq,verdict["work_check"]["eq_residual"])
        nominal=pred@fixed-mat["u"]
        eps=32*np.finfo(float).eps
        guard=abs(pred)@band+eps*(abs(pred)@abs(fixed)+abs(mat["u"]))
        b=band+eps*abs(fixed)
        lo,hi=mat["lower"],mat["upper"]
        b[(lo==0.)&(hi==0.)]=0.
        assert max(0.,max(nominal+guard))==verdict["work_check"]["guarded_inequality_excess"]
        assert max(0.,max(-(fixed-lo-b)),max(-(hi-fixed-b)))==verdict["work_check"]["guarded_variable_excess"]


if __name__=="__main__":
    close()