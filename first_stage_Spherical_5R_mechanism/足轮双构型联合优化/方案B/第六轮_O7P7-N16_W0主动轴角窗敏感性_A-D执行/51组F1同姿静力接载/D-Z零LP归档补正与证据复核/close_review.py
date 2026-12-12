"""Close read-only diagnostics and manifest the review package."""
from pathlib import Path
from check_archives import (HERE,OLD,CONSOLE,fp,load,log_evidence,write_json)


def validate_counter_evidence_fixture():
    source=(OLD/CONSOLE).read_text(encoding="utf8")
    native,post=source.split("Traceback (most recent call last):",1)
    marker="Traceback (most recent call last):"
    variants={
        "missing_final_summary":(native.rsplit("HiGHS run time",1)[0]+marker+post),
        "nonzero_simplex":(native.replace("IPM       iterations: 14","Simplex   iterations: 2\nIPM       iterations: 14")+marker+post),
        "postsolve_simplex_phase":(native.replace("Model status        : Optimal",
                                "Solving the original LP from the solution after postsolve\nModel status        : Optimal")+marker+post),
        "crossover_was_run":(native.replace("Status crossover:                                   not run",
                                           "Status crossover:                                   optimal")+marker+post)}
    for name,changed in variants.items():
        assert changed!=source
        try:log_evidence(changed)
        except AssertionError:continue
        raise ValueError(f"conflicting fixture unexpectedly accepted: {name}")
    write_json(HERE/"日志证据拒绝合成对照.json",
               dict(rejected_cases=list(variants),count=len(variants),original_console_unchanged=True,LP=0))


def main():
    validate_counter_evidence_fixture()
    q=load(HERE/"原档证据及计数字段裁定.json")
    synth=load(HERE/"序列化及关口合成结果.json")
    assert q["round_total"]==12527 and q["LP"]==q["arithmetic_correction"]==q["static_check"]==0
    assert all(val is None for val in q["archived_raw_fields"].values())
    assert synth["num_gate_cases"]==14 and synth["optimizer_calls"]==0
    for p,expected in q["immutable_files"].items():
        assert fp(Path(p))==expected,p
    e=q["solver_summary_from_console"]
    urls=q["verified_source_links"]
    text=[
        "# Paraxis · 替代 D-Z 零 LP 归档补正与原档证据复核",
        "",
        "**合成归档补正通过。原档分别支持零回交、纯内点两项运行事实的等价证据，提交分析 Agent 1 审核。**"
        "原入口的专用计数关口未执行完，底层计数字段仍为空。D-Z 独立零载见证仍缺。",
        "",
        "## 合成入口验收",
        "",
        "使用当前 SciPy 自带的原生 ObjSense 枚举和人工构造的返回数据。"
        "最小化和最大化均可写为明确的枚举类型、名字和数值。"
        "原量及前后端必要计数先作为独立文件原子归档，附加选项随后保存。"
        "注入不可序列化附加选项后，原量和必要计数仍可按原件回读。",
        "",
        "14 个关口用例已通过预期判定。三类原生计数分别缺失、前端回交字段缺失或为空、"
        "布尔值代替计数、非零回交或单纯形、501 次内点、非最优及无向量均判退。"
        "500 次边界通过。原兼容卡的回交展示值 0 不参与缺失字段的替代。"
        "补正原型与测试位于独立目录，原实案入口保持原指纹。",
        "",
        "[合成验收记录](序列化及关口合成结果.json) · [补正代码](archive_patch.py)",
        "",
        "## 实案证据关联",
        "",
        f"物理键为 {q['physical_key']}，调用标识 {q['call_id']}。只读回核预占、返回、外层退出、完整原生控制台、"
        "原临时文件和恢复件。4,321 个变量位型一致，旧工作矩阵指纹一致。没有计算该向量的物理残差、调整任何分量或校正。",
        "",
        "| 待裁定项 | 原档可支持的等价运行证据 | 原计数字段 |",
        "|---|---|---|",
        f"| 零回交 | 控制台第 {e['crossover_not_run'][0]['line']} 行明确记录回交未运行，"
        "同次调用以关闭回交配置预占，末尾完整报告也没有回交计数。旧返回卡的 0 来自可把缺值转为 0 的兼容层，"
        "只用于对照。 | 原生回交及显式前端回交字段均为空 |",
        f"| 纯内点且不超过 500 次 | 控制台第 {e['ipx_chain'][0]['line']} 至 {e['final_run_time'][0]['line']} 行"
        "完整记录 IPX 最优、内点 14 次及最终统计。日志构建 222cce7 会在最终统计里打印任何非零单纯形计数，"
        "本次未出现该行或单纯形回退、后处理单纯形求解启动迹象。 | 原生内点及单纯形字段均为空。14 来自原生控制台 |",
        "",
        "纯内点判定依据同一构建的最终统计与已核源代码。"
        "IPX 在无回交时返回非顶点解，HiGHS 的求解阶段在关闭回交时不走单纯形清理。"
        "有基时才会进入后处理单纯形热启动。控制台中的起始基构造属于 IPX 内部过程。"
        "本次针对删去最终统计、插入非零单纯形计数、插入后处理求解和改变回交状态的四个合成对照均拒绝等价判断。 "
        f"[最终统计规则]({urls['final_nonzero_counts']}) · [无回交返回分支]({urls['ipx_nonvertex_return']}) · "
        f"[回退规则]({urls['simplex_fallback_branch']}) · [后处理分支]({urls['with_basis_postsolve']}) · "
        f"[IPX 起始基]({urls['ipx_starting_basis']})",
        "",
        "上述为供独立审核的运行证据裁定。原计数字段照原状态留空，是否按该等价证据另行放行同键物理验收由审核决定。",
        "",
        "[原档证据、空字段及来源指纹](原档证据及计数字段裁定.json) · [日志负例](日志证据拒绝合成对照.json)",
        "",
        "## 停点",
        "",
        "本轮实案 LP、合成 LP、算术校正及静力回验均为 **0**。C-Z 主算通过继续有效，"
        "D-Z 独立零载见证仍缺，C-P、D-P 继续封存。数学总账 **12,527／24,000 次**，余额 **11,473 次**。",
        "",
        "[交付指纹](交付指纹.json)"]
    report=HERE/"联合审核报告.md"
    with report.open("x",encoding="utf8",newline="\n") as f:
        f.write("\n".join(text)+"\n")
    files={p.relative_to(HERE).as_posix():fp(p) for p in sorted(HERE.rglob("*")) if p.is_file()}
    write_json(HERE/"交付指纹.json",files)
    assert all(fp(HERE/n)==mark for n,mark in files.items())
    print("Verified archive evidence, four console negative fixtures and review delivery",len(files))


if __name__=="__main__":
    main()