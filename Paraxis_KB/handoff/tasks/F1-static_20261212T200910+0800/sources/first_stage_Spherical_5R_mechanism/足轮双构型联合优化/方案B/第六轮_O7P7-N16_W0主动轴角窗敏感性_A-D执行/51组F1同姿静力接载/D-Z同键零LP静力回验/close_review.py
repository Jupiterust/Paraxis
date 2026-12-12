"""Verify persisted evidence and produce the same-key D-Z review report."""
from pathlib import Path
import csv
from verify_once import (HERE,RECOVERY,MATRIX,KEY,CALL,HASHES,bound_sources,fp,read,rows,save)


def verify_archived_math(candidate,result):
    import numpy as np
    from scipy.sparse import csr_matrix
    assert result["work_matrix_sha256"]==candidate["matrix_sha256"]==HASHES[MATRIX]
    assert candidate["input_sha256"]==result["original_vector_sha256"]==HASHES[RECOVERY]
    z=np.asarray(candidate["full_4321"])
    e=np.asarray(candidate["component_error_4321"])
    raw=np.asarray(read(RECOVERY)["SciPy_return_prefix"]["x"])
    assert np.array_equal(z[:-1],np.asarray(result["foot_grid_force_N"]).ravel())
    keep=~np.isin(np.arange(4321),candidate["correction"]["columns"])
    assert np.array_equal(z[keep].view(np.uint64),raw[keep].view(np.uint64)) and np.all(e[keep]==0.)
    with np.load(MATRIX,allow_pickle=False) as a:
        eq=a["eq"]@z-a["b"]
        assert np.array_equal(eq,result["original_equilibrium_residual"])
        mat=csr_matrix((a["ub_values"],a["ub_columns"],a["ub_rows"]),shape=tuple(a["ub_shape"]))
        eqs=mat@z-a["u"]
        eps=32*np.finfo(float).eps
        g=abs(mat)@e+eps*(abs(mat)@abs(z)+abs(a["u"]))
        A=np.array([r["guarded_excess"] for r in data_rows("D-Z静力回验_11552条工作不等式.csv")],float)
        assert np.array_equal(A,eqs+g) and len(A)==11552
        lower,upper=a["lower"],a["upper"]
        guard=e+eps*abs(z)
        fixed=(lower==0.)&(upper==0.)
        guard[fixed]=0.
        assert int(sum(fixed))==result["strict_zero_variables"] and np.all(z[fixed]==0.)
        allbounds=list(data_rows("D-Z静力回验_4321个变量边界.csv"))
        assert len(allbounds)==4321 and all(float(r["guarded_lower_slack"])==value for r,value in zip(allbounds,z-lower-guard))
        assert all(float(r["guarded_upper_slack"])==value for r,value in zip(allbounds,upper-z-guard))
        assert max(0.,max(A))==result["work_max_row_excess"]
        assert max(0.,max(-(z-lower-guard)),max(-(upper-z-guard)))==result["work_max_variable_excess"]


def data_rows(name):
    with (HERE/name).open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def main():
    sources=bound_sources()
    recorded=read(HERE/"D-Z静力回验_入口核验.json")
    assert sources==recorded["source_fingerprints"]
    log=rows()
    reserved=[r for r in log if r["event"]=="static_review_reserve"]
    corrections=[r for r in log if r["event"]=="arithmetic_reserve"]
    assert len(reserved)==1 and len(corrections)<=1 and all(r.get("LP",0)==0 for r in log)
    f=HERE/"D-Z静力回验_完整约束及承力验收.json"
    result=read(f) if f.exists() else None
    candidate_path=HERE/"D-Z静力回验_补正向量与误差.json"
    candidate=read(candidate_path) if candidate_path.exists() else None
    passed=bool(result and result["passed"])
    if result:
        ver,=[r for r in log if r["event"]=="verdict"]
        ar,=[r for r in log if r["event"]=="arithmetic_return"]
        assert ver["evidence"]==fp(f)["sha256"] and ver["passed"]==passed
        assert ar["evidence"]==fp(candidate_path)["sha256"]
        verify_archived_math(candidate,result)
    summary=("**D-Z 同键零 LP 静力回验通过原严格零载约束，现提交分析 Agent 1 独立审核。**" if passed else
             "**D-Z 同键零 LP 静力回验未取得严格零载通过见证，现提交分析 Agent 1 独立审核。**")
    text=["# Paraxis · +16 mm F1 的 D-Z 同键零 LP 静力回验","",summary,"",
          f"物理键为 {KEY}，归档替代 LP 调用标识 {CALL}。"
          "只从指纹锁定的恢复向量出发，独立 D 力学矩阵、原材料格序、活动集及容差保持原档。",
          "原 D-Z 超迭代限判退和替代槽原归档故障继续保留。零回交与纯内点使用分析 Agent 1 已接受的同次运行等价证据，"
          "未补写缺失的直接计数字段。",
          "", "## 回验范围及计量", "",
          f"同键回验 1 次，原预定算术校正 {len(corrections)} 次，新增 LP、姿态及配载均为 0。"
          "授权、恢复向量、原矩阵和上游证据指纹均进入入口账。",
          f"回验标识为 {reserved[0]['id']}。数学总账 **12,527／24,000 次**，余额 **11,473 次**。"]
    if candidate:
        v=candidate["correction"]
        text.extend(["",f"原校正规则采用零基列 **{v['columns']}**。"
               f"校正分量最大误差界为 {max(v['correction_component_bound_N']):.9e} N。"
               "实际增量、六维残差及源与舍入误差界完整保留。", "",
               "[补正向量及误差](D-Z静力回验_补正向量与误差.json)"])
    if result:
        n=result["normal"][0]
        axis=result["axis_capacity_lower_Nm"]
        control=min(range(len(axis)),key=axis.__getitem__)
        ports=result["N16_part_force_check"]
        eq=result["original_equilibrium_residual"]
        text.extend(["","## 原约束及承力验收","",
            "| 项目 | 结果 |", "|---|---|",
            f"| 左足合正压力 | {n['nominal_N']:.12f} N，区间 [{n['lower_N']:.12f}, {n['upper_N']:.12f}] N |",
            f"| 右足及四轮 | {result['right_zero_cells']} 个右足格三向精确零力，四轮零力，{result['strict_zero_variables']} 个原严格零变量全验 |",
            f"| 六维平衡 | 残差 {eq}（N、N·m），原力及力矩容差分别为 10⁻⁵ N、10⁻⁶ N·m |",
            f"| {result['work_inequalities_checked']} 条工作不等式 | 最大保守超额 {result['work_max_row_excess']:.9e}，容差 10⁻⁷ |",
            f"| {result['variable_bounds_checked']} 个变量工作边界 | 最大保守超额 {result['work_max_variable_excess']:.9e}，容差 10⁻⁷ |",
            f"| 压力、单边与摩擦 | 峰压 {result['peak_pressure_kPa']:.9f} kPa。原保守最小量 {result['other_conservative_margins']} |",
            f"| CoP | 左足局部坐标为 {result['local_cop_m'][0]} m，四个半空间保守余量 {result['weighted_cop_lower_Nm'][0]} N·m |",
            f"| 十二轴容量 | 保守最小余量 {axis[control]:.9f} N·m，控制轴 {result['axis_names'][control]} |",
            f"| O₁/O₂/F/E、杆端和支承 | 同帧完整扳手已归档。最大杆端残差 {ports['residual']['rod_force_N']:.3e} N、"
            f"{ports['residual']['rod_moment_Nm']:.3e} N·m。最大支承残差 {ports['support_N']:.3e} N、"
            f"{ports['support_Nm']:.3e} N·m |",
            "", f"原验收问题为 {result['issues']}。", "",
            "[完整格力与承力验收](D-Z静力回验_完整约束及承力验收.json) · [11,552 条不等式](D-Z静力回验_11552条工作不等式.csv) · "
            "[4,321 个变量边界](D-Z静力回验_4321个变量边界.csv) · [逐格接触力与压力、摩擦](D-Z静力回验_逐格接触力与压力摩擦.csv)"])
    reasons=[r["reason"] for r in log if r["event"]=="stop"]
    if reasons:
        text.extend(["",f"停点原因为 {reasons}。"])
    text.extend(["","本结果限归档 +16 mm F1 在 ±51° 数学角窗下的定姿零载。"
          "C-Z 主算已通过，C-P、D-P 继续封存。", "",
          "[执行账](D-Z静力回验_执行账.json) · [原始流水](D-Z零LP静力回验持久流水.jsonl)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    save("D-Z静力回验_执行账.json",dict(physical_key=KEY,archived_LP_call_id=CALL,reviews=1,
         arithmetic_corrections=len(corrections),new_LP=0,round_total=12527,remaining=11473,
         passed=passed,independent_review_pending=True,sealed=["C-P","D-P"]))
    files={path.name:fp(path) for path in HERE.iterdir() if path.is_file()}
    save("交付指纹.json",files)
    assert all(fp(HERE/path)==expected for path,expected in files.items())
    print("D-Z zero-LP closure",passed,"files checked",len(files))


if __name__=="__main__":
    main()