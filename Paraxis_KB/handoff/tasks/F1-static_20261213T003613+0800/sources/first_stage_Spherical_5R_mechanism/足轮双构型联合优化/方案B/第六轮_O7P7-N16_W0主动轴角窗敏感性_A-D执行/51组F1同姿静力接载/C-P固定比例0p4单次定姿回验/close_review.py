"""Review the stored unique vector without constructing another or changing any entry."""
from csv import DictReader
from math import fsum,floor,ceil
from pathlib import Path
from verify_04 import HERE,KEY,S,M,Z_FILE,P_FILE,fp,obj,rows,save,locked_sources


def csv_rows(name):
    with (HERE/name).open(encoding="utf-8-sig",newline="") as f:
        yield from DictReader(f)


def recheck(witness,q):
    import numpy as np
    from scipy.sparse import csr_matrix
    x=np.asarray(witness["full_4321"])
    err=np.asarray(witness["full_error_4321"])
    z=obj(Z_FILE)["full_corrected_4321"]
    p=obj(P_FILE)["full_4321"]
    assert len(x)==len(err)==4321
    assert q["work_inequality_count"]==11553 and q["variable_count"]==4321
    assert all(abs(fsum((float(v),-((1-S)*a),-(S*b))))<=1.e-14 for v,a,b in zip(x,z,p))
    assert x[-1]>0.
    right=x[2162:4320:3]
    err_right=err[2162:4320:3]
    rhs=fsum(right)
    delta=fsum(err_right)+32*np.finfo(float).eps*fsum(abs(right))
    assert q["right_normal_conservative_interval_N"]==[np.nextafter(rhs-delta,-np.inf),np.nextafter(rhs+delta,np.inf)]
    assert np.all(x[:-1].reshape(-1,3)[:,:2]==0.)
    b=list(csv_rows("4321个工作变量边界回验.csv"))
    r=list(csv_rows("11553条工作不等式回验.csv"))
    assert len(b)==4321 and len(r)==11553
    limits=q["work_constraint_tol"]
    assert [i for i,a in enumerate(b) if a["strict_zero"]=="True"]==[i for i,a in enumerate(b) if float(a["lower"])==float(a["upper"])==0.]
    assert all(x[i]==err[i]==0. for i,a in enumerate(b) if a["strict_zero"]=="True")
    assert np.all(np.asarray(q["wheel_forces_N"])==0.)
    assert q["right_positive_main_witness"]==q["passed"]
    for k in (14,77):
        a=q["monitored_left_work_upper"][str(k)]
        assert float(b[k]["upper_remaining_to_tolerance"])==a["remaining_to_original_tolerance_N"]
    actual_bounds=min(min(float(a[k]) for k in ("lower_remaining_to_tolerance","upper_remaining_to_tolerance")) for a in b)
    assert abs(actual_bounds-(limits-q["max_variable_bound_excess"]))<1.e-20
    with np.load(M,allow_pickle=False) as data:
        op=csr_matrix((data["ub_values"],data["ub_columns"],data["ub_rows"]),shape=tuple(data["ub_shape"]))
        ds=op@x-data["u"]
        assert max(abs(ds-np.array([a["nominal_LHS_minus_RHS"] for a in r],float)))<1.e-11
        assert max(abs(data["eq"]@x-data["b"]-q["original_C_equilibrium_residual"]))<1.e-11
    detail=list(csv_rows("1440格接触误差回验.csv"))
    assert len(detail)==1440 and sum(int(a["side_0L_1R"]) for a in detail)==720


def main():
    chain,_=locked_sources()
    first=obj(HERE/"C-P定姿回验_入口核验.json")
    assert chain==first["fingerprints"]
    for name,mark in first["scripts"].items():
        assert fp(HERE/name)==mark
    log=rows()
    reserve=[e for e in log if e["event"]=="generation_reserve"]
    generation=[e for e in log if e["event"]=="generation_return"]
    assert len(reserve)==1 and len(generation)<=1
    assert all(v.get("LP",0)==v.get("arithmetic_correction",0)==0 for v in log)
    vf=HERE/"C-P定姿回验_唯一格力与误差.json"
    qf=HERE/"C-P定姿回验_完整约束及接口.json"
    v=obj(vf) if vf.exists() else None
    q=obj(qf) if qf.exists() else None
    if v:
        assert generation[0]["evidence"]==fp(vf)["sha256"] and v["ratio"]==S
    if q:
        verdict,=[e for e in log if e["event"]=="verdict"]
        assert verdict["evidence"]==fp(qf)["sha256"] and q["vector_sha256"]==fp(vf)["sha256"]
        assert verdict["passed"]==q["passed"]
        recheck(v,q)
    passed=bool(q and q["passed"])
    text=["# Paraxis · +16 mm F1 的 C-P 固定比例 s=0.4 定姿回验","",
        ("**C-P 主算取得可辨右足正载见证，提交分析 Agent 1 独立审核。**" if passed else
         "**固定比例定姿回验未取得通过见证，现提交分析 Agent 1 独立审核。**"),"",
        f"物理键为 {KEY}。同一 ±51° 数学窗、同一姿态、足印和材料格序。"
        "从归档的补正后 C-Z 向量和同键判退 C-P 向量，一次生成 x = 0.6 x_Z + 0.4 x_P。"
        "原容量余量变量一并按该式传递。原判退和 C-Z、D-Z 零载见证各自保留。",
        "", f"本次格力生成 **{len(generation)} 个**。新增 LP 与算术校正均为 **0 次**。"
        "冻结矩阵、端点、审核记录和源脚本均已核对指纹。",
        "", "原量误差和两端加权和的浮点误差分别保存。分量误差由两端误差的加权和、"
        "8 倍机器 epsilon 的合成舍入保护和向外舍入组成。工作行、变量界及合力／合矩各自继续传播误差。"]
    if v:
        text.extend(["","[唯一完整格力与误差向量](C-P定姿回验_唯一格力与误差.json)"])
    if q:
        low,high=q["right_normal_conservative_interval_N"]
        low_print=floor(low*1.e12)/1.e12
        high_print=ceil(high*1.e12)/1.e12
        text.extend(["","## 右足保守下界与工作边界","",
          f"右足名义法向力为 {q['normal'][1]['nominal_N']:.15f} N。"
          f"**保守下界为 {low:.17g} N**，向外显示的保守区间为 **[{low_print:.12f}, {high_print:.12f}] N**。"
          f"该工况的左足名义法向力为 {q['normal'][0]['nominal_N']:.12f} N，四轮零力。"
          "本点证据对应名义 1.0 N 查询中取得的部分接载。",
          "", "| 左足零基原列／格 | 保守工作上界超额（N） | 距原 10⁻⁷ N 容差余量（N） |",
          "|---:|---:|---:|",
          *[f"| {a['column_0']}／{a['left_cell_0']} | {a['signed_conservative_upper_excess_N']:.12e} | "
             f"{a['remaining_to_original_tolerance_N']:.12e} |" for a in q["monitored_left_work_upper"].values()],
          "", f"全部 11,553 条工作不等式最大保守超额为 {q['max_inequality_excess']:.9e}。"
          f"全部 4,321 个变量边界最大保守超额为 {q['max_variable_bound_excess']:.9e}。"
          f"最紧工作变量上界为原零基列 {q['worst_upper_column_0']}。",
          "", "## 平衡、接触和承力",""])
        cv=[abs(x)+e for x,e in zip(q["original_C_equilibrium_residual"],q["original_C_equilibrium_guard"])]
        wv=[max(abs(x),abs(y))+e for x,y,e in zip(q["body_floating_force_moment"],q["world_equilibrium_compensated"],q["world_equilibrium_guard"])]
        ax=q["axis_capacity_lower_Nm"]
        k=min(range(len(ax)),key=ax.__getitem__)
        n16=q["N16_part_force_check"]
        gr=q["port_residual_error_envelopes"]
        worst=max((a["conservative_abs_upper"]/a["tolerance"],side["side"],name,a["conservative_abs_upper"],a["tolerance"])
            for side in gr for name,a in side["groups"].items())
        text.extend([
          f"- 六维平衡按原 C 参考点和世界原点分别检查。两种参考下的最大保守力残差为 "
          f"{max(max(cv[:3]),max(wv[:3])):.6e} N，最大保守力矩残差为 {max(max(cv[3:]),max(wv[3:])):.6e} N·m。",
          f"- 两足共 1,440 个材料格逐格检查。原 {q['strict_zero_variables']} 个严格零坐标保持精确零。"
          f"压力峰值为 {q['peak_pressure_kPa']:.9f} kPa，加权 CoP 的左、右足最小保守余量分别为 "
          f"{min(q['weighted_cop_lower_Nm'][0]):.9f} N·m 与 {min(q['weighted_cop_lower_Nm'][1]):.9f} N·m。"
          "法向、压力及八分面摩擦均保留逐格误差。",
          f"- 十二轴最小保守余量为 {ax[k]:.9f} N·m，控制轴为 {q['axis_names'][k]}。"
          f"同帧 O₁/O₂/F/E、双杆两端及支承均用唯一格力向量回代。"
          f"最大支承名义残差为 {n16['support_N']:.3e} N、{n16['support_Nm']:.3e} N·m。"
          f"约束占比最高的接口检查为 {worst[1]} 侧 {worst[2]}，保守值 {worst[3]:.9e}，原阈值 {worst[4]:.1e}，单位见机读明细。",
          "", f"原验收问题为 {q['issues']}。", "",
          "[完整约束与承力结果](C-P定姿回验_完整约束及接口.json) · [逐行工作不等式](11553条工作不等式回验.csv) · "
          "[逐列工作界](4321个工作变量边界回验.csv) · [逐格压力与摩擦](1440格接触误差回验.csv)"])
    stops=[e["reason"] for e in log if e["event"]=="stop"]
    if stops:
        text.extend(["",f"停点记录为 {stops}。"])
    text.extend(["","本结论限本次 C-P 定姿主算。**D-P 继续封存**，完整同姿接载交接尚待后续规定见证。",
        "**数学总账 12,529／24,000 次**，余 **11,471 次**。","","[执行账](C-P定姿回验_执行账.json)"])
    with (HERE/"联合审核报告.md").open("x",encoding="utf-8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    save("C-P定姿回验_执行账.json",dict(physical_key=KEY,ratio=S,one_shot_reserve=reserve,generated=len(generation),
         right_positive_witness_pending_review=passed,new_LP=0,arithmetic_corrections=0,
         cumulative=12529,remaining=11471,sealed=["D-P"]))
    manifest={p.name:fp(p) for p in HERE.iterdir() if p.is_file()}
    save("交付指纹.json",manifest)
    assert all(fp(HERE/n)==h for n,h in manifest.items())
    print("C-P fixed ratio closeout",passed,"integrity verified",len(manifest))


if __name__=="__main__":
    main()