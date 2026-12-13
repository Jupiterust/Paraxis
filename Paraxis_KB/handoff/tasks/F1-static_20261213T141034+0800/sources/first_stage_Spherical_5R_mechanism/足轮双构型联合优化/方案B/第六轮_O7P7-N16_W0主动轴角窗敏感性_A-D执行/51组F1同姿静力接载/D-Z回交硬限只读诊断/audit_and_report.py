"""Reconcile the archived D-Z counters and the disjoint synthetic evidence."""
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
import re

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"D-Z原预留槽独立零载"
ROOT=HERE.parent.parent
REVIEW=ROOT/"分析Agent1_D-Z迭代停点_独立审核意见_v1.0.md"


def fp(path):
    b=path.read_bytes()
    return dict(bytes=len(b),sha256=sha256(b).hexdigest().upper())


def obj(path):
    return json.loads(path.read_bytes())


def write(name,text):
    with (HERE/name).open("x",encoding="utf8",newline="\n") as f:
        f.write(text)


def main():
    frozen={
        OLD/"D-Z_求解原量.json":"5DB98392FF1C8EB1311E9F388F899C3B02B45CD09E0B3603D32F6A38912BE1CA",
        OLD/"D-Z_调用账.json":"94010A3879571F8AC38F8397D409199A0B76E6AD5EF8B5899093681B1226776F",
        OLD/"D-Z原预留槽持久流水.jsonl":"29D27902D488076941B0A7B8FDE597B0092F1C7562F8D75F24F8B1DFF841DF38",
        OLD/"交付指纹.json":"E75D66D2E40C905F5335CF446D5C12BDE669E05883137688E582649317187DCE",
        REVIEW:"4C3C5464D60CC3A125545003027A3AD835FF3C2D19F2BB073DD121E23EB7468D"}
    immutable={str(p):fp(p) for p in frozen}
    assert all(immutable[str(p)]["sha256"]==h for p,h in frozen.items())
    manifest=obj(OLD/"交付指纹.json")
    assert len(manifest)==10 and all(fp(OLD/k)==v for k,v in manifest.items())
    raw=obj(OLD/"D-Z_求解原量.json")
    account=obj(OLD/"D-Z_调用账.json")
    events=list(map(json.loads,(OLD/"D-Z原预留槽持久流水.jsonl").read_bytes().splitlines()))
    booked,=[r for r in events if r.get("key")=="D-Z" and r.get("kind")=="LP" and r["event"]=="reserve"]
    ret,=[r for r in events if r["event"]=="return" and r["id"]==booked["id"]]
    result,=[r for r in events if r["event"]=="D_Z_raw" and r["id"]==booked["id"]]
    exitrow,=[r for r in events if r["event"]=="exit" and r["run"]==booked["run"]]
    assert raw["physical_key"]==booked["physical_key"]=="A/F1/+16mm/W0/51"
    assert raw["solve_id"]==booked["id"] and ret["status"]=="returned" and result["evidence"]==frozen[OLD/"D-Z_求解原量.json"]
    assert raw["status"]==0 and raw["success"] and raw["iterations"]==result["iterations"]==10
    assert raw["crossover_iterations"]==1186 and len(raw["x"])==4321 and all(map(math.isfinite,raw["x"]))
    assert account["iteration_gate"]==dict(passed=False,ipm=10,crossover=1186,limit=500,solver_optimal=True)
    assert booked["max_iterations"]==500 and exitrow["termination"] is None and exitrow["code"]!=0
    assert account["round_total"]==12526 and account["arithmetic_corrections"]==0
    assert not account["strict_witness_acquired"] and not any(r["event"]=="D_Z_verdict" for r in events)

    native=obj(HERE/"原生HiGHS合成结果.json")
    mock=obj(HERE/"空数据边界与看门狗验收.json")
    text=(HERE/"native-fixture-console.txt").read_text(encoding="utf8")
    replay={}
    for case in native["tests"]:
        name=case["case"]
        log=text.split(f"BEGIN NATIVE FIXTURE {name}\n",1)[1].split(f"END NATIVE FIXTURE {name} ",1)[0]
        run=bool(re.search(r"Running crossover",log,re.I))
        not_run=bool(re.search(r"Status crossover:\s+not run",log,re.I))
        if name in ("native_500_maxiter_crossover_on","native_unrecognized_crossover_limit_500"):
            assert run and case["crossover"]==1024
        elif name.startswith("native_crossover_off"):
            assert not_run and not run and case["crossover"]==0
        replay[name]=dict(native_running_crossover_line=run,native_crossover_not_run=not_run)
    rows=list(map(json.loads,(HERE/"边界模拟持久流水.jsonl").read_bytes().splitlines()))
    assert Counter(r["event"] for r in rows)=={"mock_backend_operation_started":500,"mock_backend_operation_returned":500,"mock_iteration_limit":1}
    assert rows[-1]==dict(event="mock_iteration_limit",blocked=501,started=500,completed=500)
    assert mock["native_boundary_instrumented"] is False and mock["tree_exited"] and mock["actual"]["termination"]["code"]==0
    console=fp(HERE/"native-fixture-console.txt")
    seconds=mock["actual"]["elapsed_s"]
    findings=dict(original_sha256s=immutable,archived_key=raw["physical_key"],archived_call_id=booked["id"],
        archived_native_optimal=True,archived_ipm_count=10,archived_crossover_basis_exchange_count=1186,
        archived_gate_limit=500,archived_excess=686,archived_timeout=False,archived_work_process_s=exitrow["elapsed_s"],
        archived_unmodified_x_count=4321,synthetic_console=console,native_log_checks=replay,
        native_stock_500_hard_stop_demonstrated=False,native_stock_no_crossover_demonstrated=True,
        mock_501_not_started=True,native_501_not_started_at_500_proven=False,
        watchdog_configured_deadline_s=25.,watchdog_process_tree_confirmation_s=seconds,
        watchdog_receipt_within_nominal_deadline=seconds<=25.,research_LP=0,arithmetic_corrections=0,
        rerun_F1=0,round_total=12526,remaining=11474,sealed=["C-P","D-P"])
    write("D-Z回交诊断机读结论.json",json.dumps(findings,ensure_ascii=False,indent=2)+"\n")
    report(seconds,exitrow["elapsed_s"])
    all_files={p.name:fp(p) for p in HERE.iterdir() if p.is_file()}
    for v in all_files.values():
        v.pop("path",None)
    write("交付指纹.json",json.dumps(all_files,ensure_ascii=False,indent=2)+"\n")
    print("Archived counters, 501 mock, native on/off, and original watchdog verified")


def report(seconds,old_elapsed):
    write("联合审核报告.md",f"""# Paraxis W0 · D-Z 回交硬限只读诊断

**现有 SciPy 1.16.3／HiGHS 1.8.0 接口可以在调用前关闭回交，未找到保留回交并在第 500 次基交换后硬停的选项或回调。** 原 D-Z 维持迭代关口停点，C-Z 主算零载见证继续有效。

## 原件计量

按物理键 A/F1/+16mm/W0/51、调用标识 98b11b2124dd41f8a11244f4431f7e32，把 D-Z 预占、原始返回、监督器退出和签批复核逐项关联。归档原量状态为最优，内点迭代 10 次，回交基交换 1,186 次，超出单列 500 次上限 686 次。工作进程用时 {old_elapsed:.6f} 秒，监督器没有触发时间终止。全部 4,321 个原量及旧账指纹一致。旧入口保存原量后作迭代判退，未启动算术校正。

SciPy 的 maxiter 映射到内点和单纯形迭代限值，两个返回计数分列。HiGHS 1.8.0 的 IPX 返回将原始／对偶两阶段的成功基交换相加，作为此构建的回交计数。一次未交换的 push 或失败的交换尝试不能从这个总数反推。当前公开 linprog 拒绝 HiGHS 方法的回调。原生 IPX 中断回调提供的是内点计数，回交调用处未提供逐次回交基交换计数。用总调用时间、日志轮询或者选择运行回交均不能保证第 501 次不开始。  
[IPX 参数和计量映射](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.8.0/src/ipm/IpxWrapper.cpp) · [回交计数定义](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.8.0/src/ipm/ipx/lp_solver.cc#L547) · [回交执行循环](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.8.0/src/ipm/ipx/crossover.cc) · [中断回调](https://raw.githubusercontent.com/ERGO-Code/HiGHS/v1.8.0/src/ipm/ipx/control.cc#L11)

## 合成与空数据验收

采用确定种子的 128 个合成块，独立构造 1,024 行、2,048 列的 LP。目标恒为零，常量半盒点可行，与 F1 输入无关。

| 测试 | 内点 | 回交 | 结论 |
|---|---:|---:|---|
| maxiter=500，保持原生回交 | 8 | 1,024 | 原生运行跨过第 500 次 |
| 加 crossover_iteration_limit=500 | 8 | 1,024 | 原生查询及 SciPy 透传均指为未知选项 |
| run_crossover=off，无预处理压力算例 | 8 | 0 | 原生回读 off，日志为未运行回交，最优 |
| run_crossover=off，开启原默认预处理 | 6 | 0 | 日志为未运行回交，最优 |
| maxiter=0，回交关闭 | 0 | 0 | 原生返回迭代上限 |

模拟逐次操作在第 500 次完成后拒绝启动第 501 次，流水可核实 500 个开始、500 个完成和一个拒绝。**该模拟未接入原生 IPX，只验收拦截点应具有的行为，不能为现有 HiGHS 签发 500 次回交硬限。** 原生关闭模式验证的是回交从第 1 次起不启动。

独立空数据看门狗试验保持原 25 秒配置，返回为超时，父子进程树经检查已退出。监督器在 {seconds:.7f} 秒记下终止确认，包含操作系统终止及回收耗时，因此该记录证明了超时中止，无法证明所有进程在 25.0000000 秒内已经退出。原 25 秒上限继续适用。附加合成微时限探针中，time_limit=0 返回最优，不使用该内部选项作为外层时限证据。  
[原生合成结果](原生HiGHS合成结果.json) · [原生控制台](native-fixture-console.txt) · [模拟及看门狗](空数据边界与看门狗验收.json)

## 两种做法对 D-Z 验收的影响

- **保留回交并硬限 500 次。** 当前接口未放行。需要能在原始和对偶阶段共用计数，并在下一次基交换尝试前直接停机的原生实现或等价可验证入口。触限应有明确独立状态，并排除隐式续算。如果触限时还没有取得原任务要求的可验结果，原 D-Z 仍未决。
- **在调用前关闭回交。** 原生接口经合成验收可执行，回交计数为 0。返回可为非基本的内点向量，求解器也可能在精度或最优条件不足时停止。后续只有在获批的原条件下取得完整可验向量，才能按原工作界、格力、六维平衡、十二轴容量、接触与承力接口逐项复核。原零值、负载、容差及至多一次算术校正规则继续有效。合成通过不作为 F1 通过证据。  
[HiGHS 回交选项及解的性质](https://ergo-code.github.io/HiGHS/stable/solvers/#basic-solution)

本轮新增实案 LP、F1 重跑及算术校正均为 **0**。数学总账 **12,526／24,000 次**，余 **11,474 次**。替代实案槽另行授权，C-P、D-P 继续封存。现提交分析 Agent 1 审核。  
[机读结论](D-Z回交诊断机读结论.json) · [交付指纹](交付指纹.json)
""")


if __name__=="__main__":
    main()