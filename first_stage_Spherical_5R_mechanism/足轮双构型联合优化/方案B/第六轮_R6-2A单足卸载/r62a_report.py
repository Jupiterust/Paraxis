"""Write the R6-2A decision and provenance from preserved numerical results."""
from collections import Counter
import json
import platform

import numpy as np
import scipy

from r62a_common import *
from r62a_review import better,selected_by_topology


def link(name,path,base=HERE):
    return f"[{name}](<{(base/path).as_posix()}>)"


def n(x,digits=3):
    return f"{x:.{digits}f}" if x is not None else "—"


def load_phase():
    return (
        load(HERE/"R62A_E0验收.json"),
        load(HERE/"R62A_E0对位俯仰试案.json"),
        load(HERE/"R62A_E0单项归因.json"),
        log(HERE/"R62A_路径搜索实时摘要.jsonl"),
        log(HERE/"R62A_路径逐节点原始.jsonl"),
        load(HERE/"R62A_临界帧单项归因.json"),
        load(HERE/"R62A_加密验收.json"),
    )


def budget_result():
    calls=recorded()
    by=Counter(r["stage"] for r in calls)
    assert all(by[k]<=LIMITS[k] for k in LIMITS)
    assert len(calls)<=2000
    main=Counter(r["config"].split("/")[0] for r in calls if r["stage"]=="main")
    case_caps=dict(zip((x[0] for x in SPECS),(400,400,250,250,200)))
    assert all(main[k]<=case_caps[k] for k in case_caps)
    first=Counter(r["config"].split("/")[0] for r in calls if r["stage"]=="main" and
                  not r["source"].startswith("R62A_调用_main_追加"))
    assert all(x<=150 for x in first.values())
    traces=[]
    for p in sorted(HERE.glob("R62A_调用_*.jsonl"),key=lambda p:(p.stat().st_ctime_ns,p.name)):
        part=log(p)
        assert [x["call"] for x in part]==list(range(1,len(part)+1)),p
        for x in part:
            row=dict(global_R62A_call=len(traces)+1,global_R6_call=len(traces)+3398,source=p.name,**x)
            traces.append(row)
    with (HERE/"R62A_合并调用.jsonl").open("x",encoding="utf-8") as f:
        for x in traces:
            f.write(json.dumps(x,ensure_ascii=False,default=json_default)+"\n")
    return dict(first_round_by_case=first,main_by_case=main,by_bucket=by,used=len(calls),total_R6=3397+len(calls),
                bucket_remaining={k:LIMITS[k]-by[k] for k in LIMITS},
                R62_remaining_by_parent_bucket=dict(light=6002,detailed=12653-by["main"]-by["diagnostic"],
                                                    review=1948-by["review"]),
                log_sha256={p.name:hash_file(p) for p in sorted(HERE.glob("R62A_调用_*.jsonl"))})


def main():
    zero,pitch,limits,summary,raw,crit,dense=load_phase()
    best=selected_by_topology(summary)
    registered=load(HERE/"R62A_运行输入与预算.json")["input_fingerprints"]
    assert all(hash_file(Path(k))==v for k,v in registered.items())
    scope=budget_result()
    book=sources()
    dense_by={x["case_id"]:x for x in dense}
    winners={key:min((v for (case,_),v in best.items() if case==key),key=better,default=None)
             for key in book}
    strict=[r for r in zero if not r["diagnostic"]]
    q0=sum(x["E0_pass"] for x in strict)
    qp=sum(x.get("E0_pass",False) for x in pitch)
    decision=[x["case_id"] for x in dense if x.get("E1_dense_pass") and not book[x["case_id"]]["diagnostic"]]
    aligned_coarse=[key for key,r in winners.items() if r and r.get("E1_pass") and not book[key]["diagnostic"]]
    chosen=[]
    for key,path in winners.items():
        if path is None:
            continue
        selected=[r for r in raw if (r["case_id"],r["topology"],r["path_id"])==
                  (key,path["topology"],path["path_id"])]
        selected.sort(key=lambda r:r["step"])
        for r in selected:
            r["start_type"]="legacy_wide" if book[key]["diagnostic"] else "aligned_pitched"
        chosen.extend(selected)
    table("R62A_最佳17节点逐帧.csv",chosen)
    mechanical=[]
    for key in book:
        candidates=[r for r in chosen if r["case_id"]==key and r.get("theta_phi_deg")]
        if not candidates:
            continue
        selected_nodes={candidates[0]["step"],candidates[-1]["step"]}
        selected_nodes.add(max(candidates,key=lambda x:max(abs(np.asarray(x["motor_angles_deg"]))))["step"])
        selected_nodes.add(max(candidates,key=lambda x:max(abs(np.asarray(x["theta_phi_deg"])[:,:,0]-90.).ravel()))["step"])
        for row in candidates:
            if row["step"] not in selected_nodes:
                continue
            mechanical.append({k:v for k,v in row.items() if k in (
                "case_id","topology","path_id","step","time_s","status","body_pose","theta_phi_deg",
                "motor_angles_deg","centers_C_D_P_E_W_A_m","ankle_axis_origins_m","ankle_axes_world",
                "stance_reference_m","W_A_floor_mm","foot_lowest_mm","cross_leg_min_joint_center_mm",
                "W_DP_proxy_mm","joined_left_N","joined_right_N")})
            mechanical[-1]["geometry_evidence"]="kinematic witness, occupied structure not yet verified"
            mechanical[-1]["pairs_to_review"]="cross-leg, G2 flange/frame, OC/CPE, OD/DP, DP/CPE, C/aux wheel, ankle and CPE"
    table("R62A_同帧机械复核索引.csv",mechanical)
    table("R62A_所有尝试逐帧.csv",raw)
    table("R62A_路径搜索摘要.csv",summary)
    dump("R62A_验收决策.json",dict(
        decision_scope="E1 only, no full-action candidate promotion, no CAD or window expansion",
        neutral_geometry_pass=sum(x["geometry_status"] is None for x in strict),
        neutral_load_pass=q0,pitched_load_pass=qp,winners=winners,
        coarse_E1_cases=aligned_coarse,independent_dense_E1_cases=decision,dense=dense,budget=scope,
        source_hashes=registered,script_sha256={p.name:hash_file(p) for p in HERE.glob("r62a_*.py")},
        runtime=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        solve_window_deg=10.,active_relative_half_window_deg=50.,continuous_Nm=11.16,
        workflow_status="ready_for_joint_review"))

    text=f"""# Paraxis R6-2A 单足卸载有限补充结项报告

**v1.0 执行记录 · 2026-12-01 · 提交三方联合审核**

本轮冻结了五组既有构型、两种真实自由 Roll 轴序、15 kg、μ=0.45、CoP 留边 5 mm、5 mm 压力网格和 100 kPa 数值压力上限。全程保持 θ=90°±10°、主动 ±50° 数学窗和 **11.16 N·m** 八轴持续参考。仅计算平齐站姿到 E1，C021 展足始终作为诊断。既有 C² 参考端反作用力矩保留。14 mm 原生轴序不采用上一轮试探用的 Roll 弹簧。

在等距几何条件下，**机身俯仰 0° 的 8 个起姿均未通过接触力平衡**。机身绕共用球心连线俯仰时，双球心的水平投影和高度不变，足底仍平放、平行，腿面平行，四个 θ 仍为 90°。按同样的起姿对位等式求得下表的俯仰备选，**{qp}／8** 个起姿通过完整受载检查。这是任务书明列几何等式下的俯仰工况。若后续规定机身水平为正常站姿的独立验收条件，应继续以 0° 起姿失败为准。

| 等距配置 | 0° 时最小最大被动轴残差（N·m） | 保持对位的 E0 俯仰 | 共点／14 mm 的 E0 电机峰值（N·m） |
|---|---:|---:|---:|
"""
    for key in (k for k in book if not book[k]["diagnostic"]):
        v=[r for r in limits if r["case_id"]==key]
        a=[r for r in pitch if r["case_id"]==key]
        gap=max(r["variants"]["axis_minimax"]["minimum_abs_peak_axis_residual_Nm"] for r in v)
        text+=f"| {key} | {gap:.3f} | {a[0]['pitch_deg']:.3f}° | {n(a[0].get('peak_Nm'))}／{n(a[1].get('peak_Nm'))} |\n"
    text+="\n"
    # Summarize the fixed-zero-posture attribution by counting true single
    # constraint recoveries instead of assuming the active failure family.
    for item,label in (("short_motor","短时上限"),("remove_passive","移除被动轴约束"),
                       ("remove_friction","移除摩擦限制"),("unlimited_pressure","取消压力上限"),
                       ("remove_cop_inset","移除 CoP 留边")):
        count=sum(r["variants"][item]["status"]==0 for r in limits)
        text+=f"- 0° 固定起姿只改「{label}」时，恢复 {count}／{len(limits)} 例。\n"
    text+="\n"+link("0° 起姿验收","R62A_E0验收.csv")+" · "+link("保持对位的俯仰起姿","R62A_E0对位俯仰试案.csv")+" · "+link("固定起姿单项归因","R62A_E0单项归因.json")+"\n"
    text+="""

## 17 节点联合载荷与加密

起点固定。其余 16 节点的机身空间姿态与左右载荷可分别调整。归档路径用于初始化。稀疏姿态–力预条件问题只用于生成试案，实际验收基于精确的有限承压网格 LP。固定姿态下，若逐帧最小左足余载的力解满足全部相邻载荷约束，则这组同时选取的力解构成连续采样的联合证据。否则用完整多节点 LP 复算。0–2 s 为本次数值时间轴，220 N/s 为继承的数值相邻载荷比较率。33 节点复核重建接触及压力方程。该阶段为准静态验证，机身动态和硬件行程继续保留待核状态。

| 配置 | 共点中最小 17 节点末端余载（N） | 14 mm 中最小 17 节点末端余载（N） | 33 节点复核末端余载（N） | 最佳原路径的最后验证帧／事件 |
|---|---:|---:|---:|---|
"""
    for key in book:
        a=best.get((key,TOPO[0]),{})
        b=best.get((key,TOPO[1]),{})
        c=dense_by.get(key,{})
        w=winners[key] or {}
        text+=f"| {key} | {n(a.get('terminal_left_N'))} | {n(b.get('terminal_left_N'))} | {n(c.get('terminal_left_N'))} | {w.get('verified_through','—')}／{w.get('last_event') or '—'} |\n"
    text+="\n"
    text+=f"""发出的 17 节点试案有 **{sum('path_id' in x for x in summary)}** 条。严格 E1 的条件是终端左足三维地面合力各分量在 10⁻⁵ N 内，右足独立承担整机载荷，且全程通过约束及加密。等距主构型 17 节点 E1 见证 **{len(aligned_coarse)}** 个，33 节点复核通过 **{len(decision)}** 个。表内非零余载为本次有界搜索能提供的最小已知值，未证明限制模型的全局最优解。初始 0° 主数据仍保留为起姿失败。

{link("最佳 17 节点逐帧","R62A_最佳17节点逐帧.csv")} · {link("全部试案","R62A_路径搜索摘要.csv")} · {link("33 节点验收","R62A_加密验收.json")} · {link("33 节点逐帧","R62A_加密逐节点.csv")}

## 固定末帧归因与机械边界

"""
    for row in crit:
        if row.get("geometry_status"):
            text+=f"- {row['case_id']}／{row['topology']} 第 {row['step']} 帧受 {row['geometry_status']} 约束。"
            if row.get("max_tilt_deg") is not None:
                text+=f" 最大 θ 偏差 {row['max_tilt_deg']:.3f}°，主动角峰值 {row['max_active_deg']:.3f}°。"
            text+="\n"
        else:
            variants=row.get("variants",{})
            status=row.get("strict_status")
            if not variants:
                continue
            rel=[k for k,v in variants.items() if k!="axis_minimax" and v.get("status")==0]
            gap=variants.get("axis_minimax",{}).get("minimum_abs_peak_axis_residual_Nm")
            text+=f"- {row['case_id']}／{row['topology']} 第 {row['step']} 帧的 {row.get('test_kind')} 满足几何。严格压力 LP 状态 {status}。单项放宽后可解的项目为 {', '.join(rel) if rel else '无'}。"
            if gap is not None:
                text+=f"在其余约束保留的情况下，最小最大踝轴残差为 {gap:.3f} N·m。"
            text+="\n"
    text+="\n"
    wrench_path=HERE/"R62A_零载必要力扳手.json"
    if wrench_path.exists():
        fixed=load(wrench_path)
        text+="### 在相同末帧反求强制单足承载的必要力与力矩\n\n"
        text+="静止且左脚无接触力时，右足合力为 147.15 N，其合力作用点由质心投影确定。由此反求的八轴力矩和被动轴残差是该固定姿态的必要量，有限压力格是否能分配该载荷仍以 LP 检查。\n\n"
        text+="| 配置 | 强制零载后八轴峰值（N·m） | 最大被动轴残差（N·m） | 右足 CoP 5 mm 留边裕量（mm） |\n|---|---:|---:|---:|\n"
        for key,choice in winners.items():
            item=next((x for x in fixed if x["case_id"]==key and x["topology"]==choice["topology"]),None)
            if item is not None:
                text+=f"| {key} | {item['forced_single_foot_peak_Nm']:.3f} | {item['max_absolute_axis_residual_Nm']:.3f} | {item['remaining_right_foot_CoP_margin_mm']:.3f} |\n"
        text+="\n"+link("强制单足必要力与力矩明细","R62A_零载必要力扳手.csv")+"\n\n"
    text+=f"""30.47 N·m 只用于同一姿态的短时归因。本轮保持 ±10°，±11°／±12°／±15° 未运行。与机械相关的同帧数据保留了两组球面角、上下部铰点、踝轴点与方向、轮地净空、中心距与 W／DP 投影。实体核对重点为跨腿输出件、G2 法兰与横梁、OD／DP、OC／CPE、CPE／DP、C 铰座与辅轮及脚掌支链。已知原生实体证据沿用其对应的既有外形与姿态。新构型同帧承力空间和装配扫掠仍待独立确认。

{link("临界帧单项归因","R62A_临界帧单项归因.json")} · {link("同帧机械复核索引","R62A_同帧机械复核索引.csv")} · {link("原 R6-2 实体风险与证据","R6-2_有界分级筛选结项报告.md",OLD)}

## 调用与停点

本轮共 **{scope['used']}／2,000** 次数值调用，主窗 **{scope['by_bucket']['main']}／1,500**、固定姿态归因 **{scope['by_bucket']['diagnostic']}／300**、独立复核 **{scope['by_bucket']['review']}／200**。首轮各工况不超 150 次。原 R6-2 的 3,397 次与本专项合计 **{scope['total_R6']:,}／24,000**。输入及归档指纹保持一致，补充运算的各次终止和调用保留。

R6-2 原 **0 晋级** 结论继续有效。本专项止于 E1 和三方联合审核，R6-3 和第四轮 SolidWorks 均未启动。

{link("验收与预算分账","R62A_验收决策.json")} · {link("合并调用日志","R62A_合并调用.jsonl")} · {link("输入及版本登记","R62A_路径执行登记_续1.json")}
"""
    with (HERE/"R6-2A_单足卸载有限补充结项报告.md").open("x",encoding="utf-8") as f:
        f.write(text)
    print(scope["by_bucket"],scope["used"],scope["total_R6"],decision,flush=True)


if __name__=="__main__":
    main()