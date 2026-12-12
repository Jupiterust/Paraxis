"""Summarize R6-2 receipts without dispatching numerical solvers."""
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text(encoding="utf-8-sig"))


def readl(name):
    return [json.loads(line) for line in (HERE/name).read_text(encoding="utf-8-sig").splitlines() if line.strip()]


def link(name, file, folder=HERE):
    return f"[{name}](<{(folder/file).as_posix()}>)"


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def write(label,text):
    with (HERE/label).open("x",encoding="utf-8") as stream:
        stream.write(text)


def control_summary(name,records,refits,traces):
    path=max((r for r in records if r["id"]==name),
             key=lambda r:(r.get("n_pointwise",0),r.get("scope") is None))
    bounds=[r for r in refits if r["id"]==name]
    boost=max((r.get("refit_pointwise_frames",0) for r in bounds),default=0)
    fixed_hits=[r["peak_Nm"] for r in traces if r["id"]==name and r["step"]==0 and "peak_Nm" in r]
    peak=f"{min(fixed_hits):.3f}" if fixed_hits else "—"
    return f"| {name} | {peak} | {path.get('n_pointwise',0)} | {boost or '—'} | {path.get('last_coupled_event') or '—'} |"


def main():
    phase=read("R6-2_独立复核.json")
    initial=read("R6-2_续跑前预算核算.json")
    all_traces=readl("R6-2_详细实时逐帧.jsonl")
    attempts=readl("R6-2_详细实时摘要.jsonl")
    catalog=read("R6-2_入库与预算.json")
    rescreen=read("R6-2_轻筛验收.json")
    refinement=read("R6-2_卸载局部补偿.json")
    work=phase["budget"]
    assert work["light"]==rescreen["budget"]["calls"]
    assert work["detailed"]==sum(x["number_of_calls"] for x in work["detailed_source_logs"])
    assert work["review"]==len(readl("R6-2_调用_复核.jsonl"))
    assert work["total"]==work["light"]+work["detailed"]+work["review"]<=24000
    assert len(attempts)==phase["detailed_attempts"] and catalog["unique_proposed"]==512
    stage_files=[("light","R6-2_调用_轻筛.jsonl"),
                 *[("detailed",v["file"]) for v in work["detailed_source_logs"]],
                 ("review","R6-2_调用_复核.jsonl")]
    rows=[]
    for category,name in stage_files:
        for call in readl(name):
            rows.append(dict(global_call=len(rows)+1,section=category,source_log=name,**call))
    assert len(rows)==work["total"]
    write("R6-2_全阶段合并调用.jsonl","".join(json.dumps(x,ensure_ascii=False)+"\n" for x in rows))
    refined_max=max((v.get("refit_pointwise_frames",0) for v in refinement["cases"]),default=0)
    refined_through=sum(v.get("E1_reached",False) for v in refinement["cases"])
    complete=phase["completed_chains"]
    if complete or refined_through:
        raise RuntimeError("Check the successful event chains before applying a zero-promotion conclusion.")
    short_only=[r for r in phase["checks"] if r.get("short_status")==0]
    passive_bound=[r for r in phase["checks"] if r.get("diagnostic_minimax_passive",{}).get("minimum_abs_axis_peak_Nm",0.)>.020+1.e-8]
    min_diagnostic=[(r["diagnostic_minimax_passive"]["minimum_abs_axis_peak_Nm"],r["id"],r["pair_case"])
                    for r in phase["checks"] if r["checkpoint"]=="E1_candidate" and
                    "minimum_abs_axis_peak_Nm" in r.get("diagnostic_minimax_passive",{})]
    feasible_pose_res=[r for r in phase["checks"] if r.get("strict_status")==0]
    solver_alert=[r for r in phase["checks"] if r.get("strict_status")==4 or r.get("short_status")==4]
    best_raw=[]
    for a in attempts:
        t=a.get("E1_search_diagnostic")
        if t and "candidate_peak_Nm" in t:
            best_raw.append((t["candidate_peak_Nm"],a["id"],a["pair_case"],a["attempt"],t["candidate_pose_screen"],
                             max(abs(e) for p in t["candidate_passive_residual_Nm"] for e in p)))
    best_raw.sort(key=lambda row:row[0])
    compact=defaultdict(dict)
    for v in attempts:
        if v["role"]!="compact":
            continue
        current=compact[v["id"]].get(v["pair_case"])
        if current is None or v.get("n_pointwise",0)>current.get("n_pointwise",0):
            compact[v["id"]][v["pair_case"]]=v
    result=dict(status="awaiting_joint_review",phase="R6-2",promotion_count=0,promotion=[],
                scope="The tested family did not join E0–E5. This result does not exclude all poses or routes.",
                no_R63_or_solidworks=True,budget=work,detail_configurations=phase["distinct_configurations"],
                pair_cases=phase["pair_cases"],regular_max_valid_samples=phase["maximum_pointwise_frames"],
                refined_max_valid_samples=refined_max,source_sha256={
        fn:sha(HERE/fn) for fn in ("R6-2_入库与预算.json","R6-2_轻筛验收.json","R6-2_详细验收.json",
                                  "R6-2_卸载局部补偿.json","R6-2_独立复核.json")})
    write("R6-2_晋级判定.json",json.dumps(result,ensure_ascii=False,indent=2)+"\n")
    sources=" · ".join([link("候选入库","R6-2_入库与预算.json"),link("轻筛计数","R6-2_轻筛验收.json"),
                        link("详细候选清单","R6-2_详细候选输入.json"),link("历史分支去重","R6-2_历史去重.csv")])
    text=f"""# Paraxis R6-2 有界分级筛选结项报告

**2026-12-01 · 提交三方联合审核 · 主晋级 0 个**

本轮在批准的几何、接触和力矩条件下，未找到从 800 mm 平齐站姿连续通过 E0–E5 的构型。初批固定起姿失败仅用于保留失败姿态。重新拟合初始站立后，共 **{phase['E0_distinct']}／39** 个详细配置至少一次通过 E0。常规详细筛选最长逐点通过 **{phase['maximum_pointwise_frames']} 帧**，相同初值的局部前后向补偿最长 **{refined_max} 帧**。通过的耦合前缀、逐点通过和完整事件分别列在数据中。未有候选完成真单足卸载、再落脚及随后连续首辅轮 5 N 接载的整链。

## 覆盖和预算

- 原材料共入库 **{catalog['history_records']:,}** 条历史记录，轻筛分层去重后保留 **{rescreen['unique_historical']:,}** 条。覆盖 R6-1 的 5,300 条分支、595 条第一轮幸存记录、第二／三轮可重建候选及 E4 宽角窗历史。≤40°／(40°,45°]／(45°,50°]／(50°,60°] 互斥档为 **302／418／711／2,418** 条，450±5 mm 子集为 **21／40／61／235** 条。历史通过标签随原依据保留。
- **512** 个新增配置，包含紧凑化 200／250／300／350 mm 档 **4／12／12／4**。详细配置为 **3 个对照＋24 个历史＋12 个新增＝39 个**，含 6 个紧凑化配置的 A／B 足端距配对。共保留 **{phase['detailed_attempts']}** 条详细尝试记录，涉及 **{phase['pair_cases']}** 个配置／足端距工况，并另做 **{refinement['tries']}** 条同初值卸载补偿。固定预检与实际 E1 优化初值分别计数。
- 接手时，两份详细日志合计 **{initial['detailed_used']}** 次调用，含中断的 E1 调度。保留原日志并合并追溯。全轮轻筛 **{work['light']:,}**、详细及局部补偿 **{work['detailed']:,}**、独立固定姿态复核 **{work['review']:,}**，合计 **{work['total']:,}／24,000**。有限任务完成后留有预算余额。没有为耗尽预算扩展候选或初值定义。

{sources} · {link("接手时合并预算","R6-2_续跑前预算核算.json")} · {link("结项调用摘要","R6-2_独立复核.json")} · {link("全阶段合并调用","R6-2_全阶段合并调用.jsonl")}

## E1 入口和局部复算

将 SciPy 输入的 ndarray 转为保持精确分量的 tuple 后交给缓存。随后修正 E1 静态足踝两轴的力矩投影为逐轴点积。数值分不清的 HiGHS 状态 4 用 IPM／对偶单纯形复核，调用据实计数。E0 根据各方案的真实被动脚掌重新拟合平齐初始姿态并用压力网格复核。部分近奇异试探返回不合格，均保留在失败类别中。

| 固定对照 | 复算通过的 E0 最低八轴峰值（N·m） | 常规逐点通过帧数 | 补偿后逐点通过帧数 | 常规最后耦合事件 |
|---|---:|---:|---:|---|
"""
    text+="\n".join(control_summary(name,attempts,refinement["cases"],all_traces)
                    for name in ("N0372","H4008-control","H2624-control"))
    text+="\n\n"
    best_refit=max(refinement["cases"],key=lambda r:r.get("refit_pointwise_frames",0))
    if best_refit.get("coupled_prefix_lp_status")==0:
        with (HERE/"R6-2_卸载局部补偿逐帧.csv").open(encoding="utf-8-sig",newline="") as stream:
            saved=[r for r in csv.DictReader(stream) if
                   (r["id"],r["pair_case"])==(best_refit["id"],best_refit["pair_case"])]
        last=best_refit["refit_pointwise_frames"]-1
        good=next(r for r in saved if int(r["step"])==last)
        fail=next(r for r in saved if int(r["step"])==last+1)
        normals=[x[0][2] for x in json.loads(good["coupled_forces_N"])]
        cap=max(abs(x) for x in json.loads(good["coupled_torques_Nm"]))
        text+=(f"最长的连续载荷前缀来自 **{best_refit['id']}（{best_refit['pair_case']}）**。"
               f"零基第 **{last}** 帧双足法向力为 **{normals[0]:.3f}／{normals[1]:.3f} N**，"
               f"电机峰值为 **{cap:.3f} N·m**。第 **{last+1}** 帧首先触发 `{fail['status']}`。")
        if fail["theta_phi_deg"]:
            tilt=max(abs(group[0]-90.) for leg in json.loads(fail["theta_phi_deg"]) for group in leg)
            text+=f"该帧最大 |θ−90°| 为 **{tilt:.3f}°**。"
        text+="\n\n"
    text+=f"""E0 复拟合只给出起姿受载能力。独立复核覆盖 **{len(phase['checks'])}** 个固定姿态。**{len(feasible_pose_res)}** 个复核点在持续力矩和被动踝约束下可解。检查中出现 **{len(solver_alert)}** 个仍含求解器数值异常的姿态。短时及被动轴松弛求解用于区分约束来源。后者同时保留其余压力、摩擦、CoP 与力矩约束，并计算最小最大轴力矩残差。固定姿态复核中，{len(short_only)} 个点仅在短时上限下通过。{len(passive_bound)} 个点在持续力矩下的最小最大踝轴残差仍超过 0.020 N·m。几何失败按原记录保留。

"""
    if best_raw:
        t,ident,pair,n,geom,a=best_raw[0]
        text+=f"局部 E1 搜索给出最低原始峰值 **{t:.3f} N·m**（{ident}，{pair}，模板 {n}）。此试探的几何检查为 **{geom or '通过'}**，两脚被动踝轴最大残差为 **{a:.3f} N·m**。该数值只描述试探姿态。"
    if min_diagnostic:
        val,cfg,pair=min(min_diagnostic)
        text+=f" 在可构造固定姿态的复核中，{cfg}（{pair}）的最小最大踝轴残差为 **{val:.3f} N·m**。"
    text+="\n\n"
    text+=" · ".join(link(a,b) for a,b in (
        ("详细逐帧","R6-2_详细逐帧.csv"),("卸载补偿逐帧","R6-2_卸载局部补偿逐帧.csv"),
        ("固定姿态独立复核","R6-2_独立失败姿态复核.csv"),("八轴与足载图","R6-2_固定对照_八轴与足载.png")))+"\n"
    text+="""

## 紧凑化配对和机械证据

A 组足端距随球心轨距变化。B 组足端距固定 400 mm。两个工况共同保留 400 mm 同种子锚点。下表的帧数为严格约束下的最长常规逐点前缀，包含已通过的 E0。原配置先检查正载接触与时序，再记录几何、轮心距和跨腿中心距等代理量。

| 配置 | 球心轨距（mm） | A 前缀帧数 | B 前缀帧数 |
|---|---:|---:|---:|
"""
    for cfg,by_case in sorted(compact.items(),key=lambda it:(next(iter(it[1].values()))["track_m"],it[0])):
        track=next(iter(by_case.values()))["track_m"]*1000
        text+=f"| {cfg} | {track:.0f} | {by_case.get('coupled',{}).get('n_pointwise',0)} | {by_case.get('fixed',{}).get('n_pointwise',0)} |\n"
    text+="\n"
    text+=f"""详细输出保留主辅轮的中心轨距、轮地距离、脚掌净空、跨腿铰中心距离和 W／DP 投影风险。它们可定义后续同帧实体检查需求。缩轨外形、横梁、C／D／P 承力回接、跨腿机构、DP／CPE 轴向通道以及主辅轮与脚掌扫掠仍沿用现有证据等级。450 mm 四轮 10 N 和收纳净空只保留已有路径及轻筛端点代理的适用结论。R6-2 未产生新的完整路径、原生实体或实测承载证据。

{link("紧凑配对表","R6-2_足端距详细对照.csv")} · {link("详细方案及边界","R6-2_详细方案汇总.csv")} · {link("晋级判定","R6-2_晋级判定.json")}

## 可复现性与停止条件

历史采样种子为 6201，6 个 E1 初值模板及固定姿态条件见脚本。原缓存报错前的源代码、修复检查点和常规续跑代码均已留存。原始调用日志和接手合并留档保持可核对。最终预算见独立复核 JSON，含全部详细调用源和哈希。接续控制器采用右足支撑、左脚换步与左辅轮先接地的局部路径族，以及共点／14 mm 两种 C² 踝轴模型和原矩形足板。预定时间轴、局部根跟踪与步长条件限制了本次数值结果的适用范围。有限试验未找齐整链，仍可保留 N0372 完整基线与各历史候选的局部证据。

{link("主求解脚本","r62_detailed.py")} · {link("局部补偿脚本","r62_refine.py")} · {link("独立复核脚本","r62_review.py")} · {link("绘图脚本","r62_plot.py")}

**结项状态为等待三方审核。** R6-3、第四轮 SolidWorks、结构冻结和采购均未启动。
"""
    write("R6-2_有界分级筛选结项报告.md",text)
    print(result["budget"],result["regular_max_valid_samples"],result["refined_max_valid_samples"])


if __name__=="__main__":
    main()