"""Close the supplemental no-solve review and pin all outputs."""
from collections import Counter
from difflib import unified_diff
import os
import numpy as np

from meter_lp import HERE,ARCH,LOG,rows,read,locked,log,sha,hashbytes,reserve,write
from reduction_entry import versions

PREV="47DCE633F4E3254B9B9800E5F5236DEC4E999957C863B1744634B4DA64FE2643"
OLD_MF="3379EA306EDB77ABF1065B4ED908B56E3053519DEF706EA14E081FAC244E2434"


def output(name,body):
    with (HERE/name).open("x",encoding="utf8",newline="\n") as f:
        f.write(body)
        f.flush(); os.fsync(f.fileno())


def main():
    old=(ARCH/"51组四槽持久流水.jsonl").read_bytes()
    assert hashbytes(old)==PREV and LOG.read_bytes().startswith(old)
    assert sha(ARCH/"交付指纹.json")==OLD_MF
    old_mf=read(ARCH/"交付指纹.json")
    for n,x in old_mf.items():
        b=(ARCH/n).read_bytes()
        assert x==dict(bytes=len(b),sha256=hashbytes(b)),n
    allrows=rows()
    tail=allrows[len(old.splitlines()):]
    assert not any(x["event"] in ("F1_static_pass","D-F0_pass","D-F1_pass","meter_fault") for x in tail)
    reserves=[x for x in tail if x["event"]=="reserve"]
    assert not any(x["kind"] in ("LP","root","D_explicit") for x in reserves)
    returned={x["id"]:x for x in tail if x["event"] in ("return","aborted_reserved")}
    assert all(x["id"] in returned for x in reserves if x["kind"]!="CZ_normal_report")
    ver=versions()
    e,=[r for r in tail if r["event"]=="CZ_normal_empty_pass" and r["versions"]==ver]
    a,=[r for r in tail if r["event"]=="CZ_normal_archive_pass" and r["versions"]==ver]
    s,=[r for r in tail if r["event"]=="CZ_normal_synthetic_pass" and r["versions"]==ver]
    ecard=locked("法向化简空数据验收.json",e["evidence"])
    a_card=locked("原C-Z矩阵化简与系数核验.json",a["evidence"])
    syn=locked("C-Z法向化简合成验收.json",s["evidence"])
    assert len(ecard["denials"])==8 and syn["synthetic_only"] and not syn["may_open_downstream"]
    check={}
    for case in syn["cases"]:
        data=locked(case["stage"],case["evidence"])
        assert data["input_sha"]==case["input"] and data["synthetic_only"] and not data["may_open_downstream"]
        inp=locked(case["stage"].replace("_验收.json","_输入.json"),case["input"])
        assert inp["mark"]=="synthetic_only" and inp["shape"]==[697,4321]
        assert data["result"]["passed"]==case["pass_expected"]
        check[case["case"]]=data["result"]
    normal=check["normal"]
    error=check["error"]
    assert normal["correction"]["dimension"]==3 and normal["correction"]["one_correction"]
    assert error["robust_original_LP_bound_overrun"]>1e-7
    assert a_card["no_F1_candidate_vector_created"]
    rc=a_card["matrix"]
    first=next(r for r in tail if r["event"]=="pack_start")
    end=next(r for r in tail if r["event"]=="pack_end" and r["run"]==s["run"])
    times={f"{p}/{q}":sum(r["duration_ns"] for r in tail if r["event"]=="pack_end" and
                        (r["pack"],r["sub"])==(p,q))/1e9 for p,q in (("C","51"),("D","51"),("D","common"))}
    write("C-Z法向化简补正计量账.json",dict(previous_failure_charged=True,
        prior_C_51_s=first["prior_sub_ns"]/1e9,C_51_before_report_s=end["cumulative_ns"]/1e9,
        new_stage_time_before_receipt_s=times,operations=Counter(x["kind"] for x in reserves),
        empty=digest_event(e),archive=digest_event(a),synthetic=digest_event(s),registered_sources=ver,
        retained_old_manifest_records=len(old_mf),new_LP=0,new_F1_vectors=0,new_pose=0,new_geometry=0,
        unchanged_round_total=12524,remaining=11476,sealed_slots=["D-Z","C-P","D-P"],
        C_Z_replacement_authorized=False))
    f=ARCH/"static_lp.py"
    patch=list(unified_diff(f.read_text(encoding="utf8").splitlines(keepends=True),
                          (HERE/"static_lp_candidate.py").read_text(encoding="utf8").splitlines(keepends=True),
                          fromfile="archived/static_lp.py",tofile="static_lp_candidate.py"))
    new=(HERE/"normal_cz.py").read_text(encoding="utf8").splitlines(keepends=True)
    patch.extend(unified_diff([],new,fromfile="/dev/null",tofile="normal_cz.py"))
    output("C-Z法向化简补正.diff","".join(patch))
    rowmax=float(max(a_card["coefficient_residual_by_axis"]))
    projerr=float(max(a_card["projected_floating_torque_row_residual_upper_Nm"]))
    eqmax=float(max(abs(np.array(normal["original_equilibrium_residual"]))))
    mmin=float(min(normal["axis_capacity_lower_Nm"]))
    output("联合审核报告.md",f"""# Paraxis W0 · C-Z 法向变量化简与合成验收

**补正通过空数据和合成验收，提交分析 Agent 1 审核。** F1 实案格力未生成。原 C-Z 失败槽继续计账，替代 C-Z 仍待单独批准。D-Z、C-P、D-P 继续封存。

## 推导与适用边界

设左足某格在共同参考点下的力臂为 (x, y, h)，力为 (fx, fy, fz)。左足材料均水平共面，h 对所有受力格相同。C-Z 固定右足和四轮零力，外载仅为竖直重力，因此原平衡要求 Σfx = Σfy = Mz = 0。逐格消去切向力时，Fz 原样保留；Mx 中的 −hΣfy 及 My 中的 hΣfx 均为零；Mz 置零后仍等于原指定值。所需的全六维合扳手保持。

- 法向格力和面积保持，故每格法向、承压以及按 Fz 加权的 CoP 行保持。切向力置零时各八分面摩擦行继续满足，对原本严格零力的右足及切除格保持三向零。左右足力学不发生交换。
- 固定 F1 下，左足接触力到十二轴的映射可由左足合扳手映射因子化。逐列对照的最大残差为 **{rowmax:.3e} N·m/N**。按原摩擦墩及 147.15 N 合法向力，在浮点矩阵上投影切向力造成的最大轴矩残差界为 **{projerr:.3e} N·m**。理想冻结力学模型中，轴矩、容量余量变量和目标 −m 保持。临界矩阵行保留浮点误差验收。
- 反向将 696 个有效左足法向力和原容量余量变量嵌回 **4,321** 维，逐条核原矩阵。投影和嵌回在上述数学条件下成立；本次仅验收程序及误差路径。未来若仅得到化简失败、中止，或边界误差无法覆盖，原 C-Z 可行性仍判未决。

## 原矩阵和一次校正

只读核对归档原 C-Z NPZ，复建的目标、等式、不等式及上下界逐值一致。选取原格序的 **696＋1＝697 列**。删去的 **{rc['eliminated_ub_rows']:,}** 条不等式在非负变量上下文中自动成立，保留 **{rc['retained_ub_rows']}** 条有效行，包含左足 CoP 及十二轴容量。回填验收仍复核全部 **{rc['original_ub_rows']:,}** 条原不等式和原变量边界，不把删行当作验收豁免。[原矩阵、列映射与秩复核](原C-Z矩阵化简与系数核验.json)

有效平衡为 Fz、Mx、My，秩 **3**；Fx、Fy、Mz 在法向空间为结构零，且原右侧为零。用原物理格序选一组有内余量的三个法向列，执行至多一次 3×3 算术校正，无回退基。按残差、系数及右侧误差界检验逆扰动，并把修正区间传播至原不等式、法向、压力、摩擦、CoP 和轴矩。法向之外的三项在输出原量上单独复核，不引入切向分量。候选的同姿原 O1/O2/F/E 及长杆接口校验仍接在原接触检查之后，由未来获批的实案验证调用。[补正代码差异](C-Z法向化简补正.diff)

## 验收结论

| 验收项 | 合成结果 |
|---|---|
| 正常回填 | 使用 697 维输入及一次算术校正输出 4,321 维。原六维残差最大分量 **{eqmax:.3e}**（力 N、矩 N·m），十二轴最小保守容量余量 **{mmin:.6f} N·m**，原接触约束与精确零力格通过。 |
| 平衡超限 | 原六维预检查拒绝，未执行校正。 |
| 压力超限 | 原变量边界拒绝，未执行校正。 |
| 误差界超限 | 名义可嵌回，原工作边界的保守超额为 **{error['robust_original_LP_bound_overrun']:.3e} N**，超过 10⁻⁷ 的签批数值口径，拒绝。 |
| 门槛与空数据 | 非共面材料及非零 Mz 反例受拒；空数据拒绝替代 C-Z、D-Z、C-P、D-P、实案几何及求根。原监督器终止空数据进程树并核验父子进程退出。 |

合成正例保留完整原量和一次校正结果。上述数据均标记为合成，不赋予 C-Z 或后续槽放行。当前验收覆盖原矩阵、力矩容量与接触检查；同帧部件扳手的真实负载读回仍属未来替代实案验证。[空数据验收](法向化简空数据验收.json) · [合成数据与原量索引](C-Z法向化简合成验收.json)

原 22 项交付逐项核对一致，C-Z 原失败预占继续计账。C／51 时钟带入 **{first['prior_sub_ns']/1e9:.7f} 秒**，合成验收后累计 **{end['cumulative_ns']/1e9:.7f} 秒**。本报告与尾段收据仍由原监督器计量。实案 LP、根、CAD、F1 姿态及配载均 **0 次**。数学总账 **12,524／24,000**，余 **11,476**。[计量账与入口指纹](C-Z法向化简补正计量账.json) · [持久流水](C-Z化简补正持久流水.jsonl) · [尾段回执](尾段持久回执.json)
""".replace("摩擦墩","摩擦锥"))
    manifest={}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and not p.name.endswith((".stdout.txt",".stdout.stderr.txt")) and p.name not in (
                 LOG.name,"交付指纹.json","尾段持久回执.json"):
            b=p.read_bytes()
            manifest[p.relative_to(HERE).as_posix()]=dict(bytes=len(b),sha256=hashbytes(b))
    write("交付指纹.json",manifest)


def digest_event(e):
    return dict(run=e["run"],evidence=e["evidence"],event=e["event"])


if __name__=="__main__":
    with reserve("CZ_normal_report","no-solve supplemental review and measured receipt"):
        main()
