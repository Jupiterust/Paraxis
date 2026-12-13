"""Archive the first failed 51-group gate without another solve."""
from pathlib import Path
import os
import numpy as np

from meter_lp import HERE,F1,LOG,AUTH,SLOTS,hashbytes,locked,log,reserve,read,rows,sha,write
from fixed_inputs import BASELINE,F1_MANIFEST


def output(path,text):
    with path.open("x",encoding="utf8",newline="\n") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())


def main():
    d=(F1/"D-F1原预留槽持久流水.jsonl").read_bytes()
    assert hashbytes(d)==BASELINE and LOG.read_bytes().startswith(d)
    assert sha(F1/"交付指纹.json")==F1_MANIFEST
    for n,info in read(F1/"交付指纹.json").items():
        b=(F1/n).read_bytes()
        assert info==dict(bytes=len(b),sha256=hashbytes(b))
    history=rows()[len(d.splitlines()):]
    permit=[x for x in history if x["event"]=="reserve" and x.get("kind")=="LP"]
    one,=permit
    assert one["key"]=="C-Z" and one["authorization_sha256"]==AUTH and one["method"]=="highs-ds"
    answer,=[x for x in history if x["event"]=="F1_static_raw" and x["solve_id"]==one["id"]]
    stop=locked("C-Z_求解原量.json",answer["evidence"])
    assert stop["iterations"]==500 and stop["status"]==1 and not stop["success"] and "x" not in stop
    assert not any(x["event"]=="F1_static_pass" for x in history)
    assert not any(x["event"]=="reserve" and x.get("kind") in ("root","D_explicit") for x in history)
    assert sha(HERE/"C-Z_LP矩阵与格序.npz")==one["model_sha256"]
    ret,=[x for x in history if x["event"]=="return" and x.get("id")==one["id"]]
    spent=(ret["at_ns"]-one["at_ns"])/1e9
    assert spent<25
    last=[x for x in history if x["event"]=="F1_static_preflight_pass"][-1]
    prep=locked("F1静力入口验收.json",last["evidence"])
    ctx=locked("F1同姿质量与支承接口原量.json",prep["fixed_pose_context"])
    for side in "CD":
        assert sha(HERE/f"{side}_同姿冻结力学矩阵.npz")==prep["static_assets"][side]
    priorctx=ctx["zero_load_unique_effort"]
    minima=float(min(priorctx["margin_Nm"]))
    bound_axis=ctx["twelve_axis_labels"][int(np.argmin(priorctx["margin_Nm"]))]
    with np.load(HERE/"C-Z_LP矩阵与格序.npz",allow_pickle=False) as npz:
        n=int(len(npz["c"]))
        nf=int(np.sum(npz["lower"]!=npz["upper"]))
        eq,ineq=npz["eq"].shape[0],int(npz["ub_shape"][0])
        areas=npz["area"]
        cells_per_side=[int(np.count_nonzero(areas[npz["side"]==s])) for s in (0,1)]
    subclock={}
    for pack,sub in (("C","51"),("D","51"),("D","common")):
        ends=[x for x in history if (x["pack"],x["sub"])==(pack,sub) and x["event"]=="pack_end"]
        subclock[pack+"/"+sub]=sum(x["duration_ns"] for x in ends)/1e9
    sealed=list(SLOTS[1:])
    for key in sealed:
        log("F1_static_dependency_sealed",key=key,intended_pack=key[0],intended_sub="51",
            reason="C-Z reached the approved iteration limit without a witness",
            predecessor_id=one["id"])
    stop_row=dict(key="C-Z",purpose="one fixed F1 zero-load main LP",authorization_sha256=AUTH,
               actual_reservations=len(permit),LP_reserve=one,LP_return=ret,solver_raw=stop,
               raw_sha256=answer["evidence"],elapsed_reserved_s=spent,authorized_iterations=500,authorized_seconds=25,
               completed_witnesses=0,remaining_dependencies_sealed=sealed,cutout_pressure_cells_remaining_by_side=cells_per_side,
               original_model_shape=dict(cols=n,unfixed_cols_before_presolve=nf,equality_rows=eq,inequality_rows=ineq),
               analytic_necessary_result_only=priorctx,global_lp_feasibility="undetermined",
               added_this_study_C_D_clock_s_before_report=subclock,round_solve_total=12524,remaining=11476)
    write("51组静力停点与调用账.json",stop_row)
    md=f"""# Paraxis W0 · 51 组 F1 定姿接载停点报告

**C-Z 在 500 次迭代上限处停止，未返回格力向量。** 唯一 C-Z 槽已计账，按签批关口停下。D-Z、C-P、D-P 均未启动，未形成零载见证、正载下界或同姿凸组合证书。F1 的 51° 独立几何结论保留。

| 原预留槽 | 状态 |
|---|---|
| C-Z · HiGHS DS | 调用 1 次。SciPy 状态 1，HiGHS 模型状态 14，达到 500 次迭代，未给出原向量。 |
| D-Z · 独立矩阵＋HiGHS IPM | 停在 C-Z 的前置条件。 |
| C-P · 主正载查询 | 未开放。 |
| D-P · 独立正载核验 | 未开放。 |

## 已核证据与失败范围

- 双侧固定 F1 坐标、已核的独立几何及材料位姿没有变化。C 采用材料多边形裁剪与接触点虚功映射，D 用留料矩形相减和世界扳手拼装独立矩阵。世界点最大差 **{prep['comparisons']['points']:.3e} m**，十二轴力映射系数最大差 **{prep['comparisons']['motor_map']:.3e} N·m/N**。保留有限面积和 15 kg 分布式质量。两侧各 **{cells_per_side[0]}** 个有材料格，完整格序保留被切格和严格零力格。[矩阵及源指纹复核](F1静力入口验收.json)
- C-Z 提交矩阵为 **{n} 列、{eq} 个等式、{ineq} 个不等式**，预消元前 **{nf} 列**未固定。原四轮及右足零力通过变量边界固定，八分面摩擦与承压采用公开列在入口文件中的微小向内数值裕量。实际触发的是迭代数上限，预占至异常返回 **{spent:.7f} 秒**，求解器未报不可行。[C-Z 原矩阵](C-Z_LP矩阵与格序.npz) · [HiGHS 原始返回](C-Z_求解原量.json)
- 同姿左单足承担全部 15 kg 重力时，全身平衡唯一确定左足合扳手。由该扳手算得十二轴名义上的最小持续容量余量是 **{minima:.6f} N·m**，由 **{bound_axis}** 控制。该算术结果只核对合扳手层面的名义容量；各保留材料格的承压、摩擦、CoP 和有界平衡仍无完整格力见证。[F1 冻结质量与支承接口原量](F1同姿质量与支承接口原量.json)

若另批恢复 C-Z，可先审核法向变量化简。该零载工况的左足材料共面且齐平，其余接触为零，整机外载只有重力。对任何满足六维平衡的格力分配，去掉所有格内切向力仍保留总法向力、CoP 和俯仰／横滚力矩；原总切向力与偏航力矩均为零，去掉它们后合扳手保持不变。若按已核的固定姿态扳手映射保留十二轴容量行，则可只用左足的法向格力求解，并按原格序补回严格零值。此化简和任何替代槽均未执行。

## 停点与调用账

C-Z 预占标识为 {one['id']}，消耗 **1 次**。本轮 C／51 已用 **{subclock['C/51']:.7f} 秒**，D／51 只消费了 **{subclock['D/51']:.7f} 秒**的空数据验收；D 共用前置 **49.6796602 秒**，另计本次合卷及尾段。49 组继续封存。数学累计 **12,524／24,000 次**，剩余 **11,476 次**。停在三方审核。[停点及调用账](51组静力停点与调用账.json) · [原监督流水](51组四槽持久流水.jsonl) · [尾段回执](尾段持久回执.json)
"""
    output(HERE/"联合审核报告.md",md)
    manifest={}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and not p.name.endswith((".stdout.txt",".stdout.stderr.txt")) and p.name not in (
                  LOG.name,"交付指纹.json","尾段持久回执.json"):
            b=p.read_bytes()
            manifest[p.relative_to(HERE).as_posix()]=dict(bytes=len(b),sha256=hashbytes(b))
    write("交付指纹.json",manifest)

if __name__=="__main__":
    with reserve("F1_static_report","first gate stop; no further solve"):
        main()
