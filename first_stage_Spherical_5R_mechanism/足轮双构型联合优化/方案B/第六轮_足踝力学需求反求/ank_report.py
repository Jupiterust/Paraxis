"""Finalize checked evidence, comparison matrix and Chinese report without numerical solves."""
import platform
from itertools import chain

import numpy as np
import scipy
from ank_common import *


def sub(name): return readl(HERE/name)

def safe(s): return s or {}

def link(label,file,where=HERE):
    return f"[{label}](<{(where/file).as_posix()}>)"

def fmt(v,dec=3):
    return "—" if v is None else f"{v:.{dec}f}"

def simple(x):
    return None if x is None or x.get("status")!=0 else x

def dirs_of(s):
    by={x["direction"]:x for x in s.get("support",())}
    return {name:[-by[name+"_min"]["projection_Nm"],by[name+"_max"]["projection_Nm"]]
            for name in LABELS if all(by.get(name+t,{}).get("status")==0 for t in ("_min","_max"))}


def force_of(s,side=0,contact=0):
    return s["forces_N"][side][contact][2] if s and "forces_N" in s else None


def budgets_result():
    review=read_json(OLD/"R62A_验收决策.json")
    prior=review["budget"]["total_R6"]
    logs=[]; outputs={}
    for p,rows in budgets():
        assert [x["call"] for x in rows]==list(range(1,len(rows)+1)),p
        outputs[p.name]=digest(p)
        for x in rows:logs.append(dict(specialty_call=len(logs)+1,total_R6_call=prior+len(logs)+1,log=p.name,**x))
    n=Counter(r["package"] for r in logs)
    nstatuses={k:dict(Counter(str(r["status"]) for r in logs if r["package"]==k)) for k in n}
    assert all(n[k]<=LIMITS[k] for k in n) and len(logs)<=3000 and prior+len(logs)<=24000
    with (HERE/"总调用合并.jsonl").open("x",encoding="utf-8") as f:
        for r in logs:f.write(json.dumps(r,ensure_ascii=False,default=jsval)+"\n")
    return dict(baseline_R6=prior,used=len(logs),total_R6=prior+len(logs),by_package=n,limits=LIMITS,
                status_by_package=nstatuses,logs_sha256=outputs)


def merge_tables(s,u,w,air,old):
    flat=[]
    for stage,rows in (("stand",s),("unload",u),("wheel",w)):
        for x in rows:
            base=dict(case=x["case"],topology=x["topology"],stage=stage,event=x.get("event",x.get("key")),
                      frame=x.get("frame"),mode=x.get("mode"),angles_deg=x.get("angles_deg"),theta_phi_deg=x.get("theta_phi_deg"),
                      origins_m=x.get("ankle_origins_m"),axes_world=x.get("ankle_axes_world"),sole_gap_mm=x.get("foot_lowest_mm"),
                      geometry=x.get("geometry_status",x.get("geometry")),archive_left_N=x.get("archive_joined_left_N"))
            variants=x.get("refs",x.get("pressure_and_torque_polytope",{}))
            for k,v in variants.items():
                r=simple(v.get("archived_C2"))
                flat.append(dict(base,reference=k,axis_intervals_Nm=dirs_of(v),
                    fitted_C2_status=v.get("archived_C2",{}).get("status"),selected_C2_ankle_transfer_Nm=r.get("required_transfer_Nm") if r else None,
                    selected_C2_motor_Nm=r.get("torques_Nm") if r else None,
                    selected_C2_contact_N=r.get("forces_N") if r else None,
                    selected_C2_CoP=r.get("CoP_world_m") if r else None,
                    C2_reference_matrix=v.get("reference_map_motor_per_Nm"),
                    archived_demand_Nm=x.get("C2_transfer_Nm")))
    for x in air:
        flat.append(dict(stage="air",case=x.get("case",PRIMARY),topology=x["topology"],frame=x["frame"],event=x.get("tag"),
                         angles_deg=x.get("angles_deg",x.get("free_sole",{}).get("angles_deg")),
                         gravity_axis_Nm=x.get("gravity_axis_Nm",x.get("free_sole",{}).get("gravity_axis_Nm")),
                         sole_gap_mm=x.get("sole_gap_mm",x.get("free_sole",{}).get("sole_gap_mm")),
                         locked_yaw_reaction_Nm=x.get("locked_yaw_reaction_Nm"),C2_reference_state=x.get("locally_restoring")))
    for x in old:
        flat.append(dict(stage="historical_switch",case=x["case"],topology=x["top"],frame=x["frame"],event=x["branch"],
                         angles_deg=x["angles_deg"],theta_phi_deg=x["theta_phi_deg"],origins_m=x["ankle_origins_m"],
                         axes_world=x["ankle_axes_world"],sole_gap_mm=x["foot_lowest_mm"],mode=x["mode"],
                         archive_contact_forces_N=x["archived_contact_forces_N"],archive_peak_motor_Nm=x["archived_peak_motor_Nm"]))
    tab("四工况逐帧力学需求表.csv",flat)


def create_mass(rows):
    cells=[]
    for x in rows:
        for stage in ("horizontal_E0","unload_last","A_5N","W_zero"):
            if stage not in x: continue
            y=x[stage]; inv=simple(y.get("inverse")); c2=simple(y.get("archived_C2"))
            cells.append(dict(case=x["case"],topology=x["topology"],mass_kg=x["mass_kg"],method=x["scenario"],
                event=stage,nominal_remainder_kg=y.get("chassis_nominal_kg"),remaining_chassis_kg=y.get("remaining_chassis_kg"),
                COM_m=y.get("center_of_mass_m"),inverse_status=safe(y.get("inverse")).get("status"),
                inverse_left_N=force_of(inv),inverse_ankle_Nm=inv.get("required_transfer_Nm") if inv else None,
                inverse_CoP=inv.get("CoP_world_m") if inv else None,inverse_peak_motor_Nm=inv.get("peak_Nm") if inv else None,
                C2_status=safe(y.get("archived_C2")).get("status"),C2_left_N=force_of(c2),
                C2_ankle_Nm=c2.get("required_transfer_Nm") if c2 else None,C2_CoP=c2.get("CoP_world_m") if c2 else None,
                C2_peak_motor_Nm=c2.get("peak_Nm") if c2 else None,airborne=x.get("airborne",{}).get("angles_deg"),
                mass_ledger="real loaded parts, CAD inertia and allowable CG changes await component measurements"))
    tab("质量敏感性对照.csv",cells)
    return cells


def howto():
    content="""# 复跑说明

使用 Python 3.12、NumPy 2.2、SciPy 1.16 和 Matplotlib。将各 ank_*.py 复制到方案 B 下同层的新研究目录，保留历史目录的相对位置。求解输出使用独立账本和排他写入。请在空的研究目录运行。

建议先设环境变量 OPENBLAS_NUM_THREADS=1、OMP_NUM_THREADS=1，然后按次序执行以下命令。当天实际记录因早期站立分配触及子包上限，由独立复核包补齐遗漏对照。当前脚本的站立支持方向分配较紧以避免重复该调度，输出范围按最终记录为准。

```text
python -X utf8 -B ank_contact.py
python -X utf8 -B ank_events.py air
python -X utf8 -B ank_events.py wheel
python -X utf8 -B ank_return.py
python -X utf8 -B ank_wheel_check.py
python -X utf8 -B ank_stow.py
python -X utf8 -B ank_verify.py mass
python -X utf8 -B ank_verify.py verify
python -X utf8 -B ank_side.py
python -X utf8 -B ank_intersection.py
python -X utf8 -B ank_projection.py
python -X utf8 -B ank_margin.py
python -X utf8 -B ank_hull.py
python -X utf8 -B ank_mechanical.py
python -X utf8 -B ank_report.py
python -X utf8 -B ank_plot.py
```

静态可行集采用线性压力、摩擦与虚功映射。支持方向的证据是静态凸集投影。关键 C021 支持方向带稀疏压力分配证书。单次 LP 达到迭代或时间上限的记录保留求解状态。这个状态对应证据不足。
"""
    with (HERE/"复跑说明.md").open("x",encoding="utf-8") as f:f.write(content)


def main():
    s=sub("水平与俯仰站立联合可行集.jsonl")
    u=sub("卸载逐帧联合可行集.jsonl")
    w=sub("切换候选逐事件.jsonl")
    air=sub("零载回位逐姿态.jsonl")
    ra=sub("抬脚摆动再落脚代表姿态.jsonl")
    old=sub("历史切换逐事件.jsonl")
    exact=sub("同角可行集交集.jsonl")
    projected=sub("同角异构型投影.jsonl")
    potential=sub("固定弹性规律回代.jsonl")
    fast=sub("连续固定规律保守回代.jsonl")
    dense=read_json(HERE/"独立加密验收.json")
    mrows=sub("质量敏感性逐工况.jsonl")
    assert len(s)==16 and len(u)==64 and len(w)==14 and len(air)==24 and len(ra)==6 and len(dense)==5
    assert len({(x["case"],x["topology"],x["frame"]) for x in u})==64
    assert len(exact)==10 and len(fast)==12
    cfg=read_json(HERE/"输入指纹与执行登记.json")
    assert all(digest(Path(path))==h for path,h in cfg["file_sha256"].items())
    bill=budgets_result()
    merge_tables(s,u,w,air+ra,old)
    mc=create_mass(mrows)
    choose=next(x for x in s if (x["case"],x["topology"])==(PRIMARY,TOPO[0]) and x["key"].endswith("horizontal_E0"))
    stand0=choose["refs"]["C2_remote"]
    moments=dirs_of(stand0)
    coupled_sum=next(x["projection_Nm"] for x in stand0["support"] if x["direction"]=="pitch_sum")
    need0=float(choose["C2_transfer_Nm"][1]+choose["C2_transfer_Nm"][3])
    same_1d=read_csv(HERE/"同角单轴交集裕量.csv")
    lower_1d=min(float(x["width_Nm"]) for x in same_1d if x["status"]=="positive")
    exact_wheel=next(x for x in sub("切换精确配载与收纳反力.jsonl") if x["topology"]==TOPO[0] and x["event"]=="A_5N")
    isolated_min_A=force_of(exact_wheel["actual"]["at_least"],0,2)
    stop_wheel=sub("远端弹性与本地止挡分账.jsonl")
    max_stow=max(z["assumed_stop"]["peak_Nm"] for z in stop_wheel if z["event"]=="W_terminal" and z["assumed_stop"]["status"]==0)
    wheel_proxy=min(float(x["signed_plate_wheel_proxy_mm"]) for x in read_csv(HERE/"C021收纳板轮净距代理.csv"))
    maxima=[]
    for x in exact:
        if not x["results"]:continue
        val=x["results"][-1]
        if val.get("solver_status")==0:
            maxima.append((val["extra_loss_Nm"],x["frame"],x["topology"]))
    conflict=sum(c[0]>1e-6 for c in maxima)
    levels=[x for x in fast if (x.get("extra_loss_Nm") is not None and x["extra_loss_Nm"]<=1e-6 and not x["omitted"])]
    controlled_terminal=[r for r in u if r["frame"]==16]
    c021_min=min(force_of(r["refs"]["C2_remote"]["minimum_left"]) for r in controlled_terminal if r["case"]==PRIMARY)
    transfer_fit=[r.get("extra_loss_Nm") for r in fast if r["scope"]=="17_nodes_plus_horizontal_E0" and r["status"]==0]
    wheel_fit=[r.get("extra_loss_Nm") for r in fast if r["scope"]=="additional_isolated_wheel_snapshots" and r["status"]==0]
    matches=[r for r in projected if r.get("intersection",{}).get("solver_status")==0]
    match_overlap=sum(r["intersection"]["extra_loss_Nm"]<=1e-6 for r in matches)
    conservative_sweep_input=CAD/"E5_逐对净距最近点与交体.csv"
    supplemental_hashes={str(path):digest(path) for path in (conservative_sweep_input,
        R62/"r62_catalog.py",OLD/"r62a_common.py",OLD/"r62a_path.py")}
    inverse_zeros=[r for r in controlled_terminal if simple(r.get("strict_zero_before_law")) is not None]
    zero_fit=[r for r in controlled_terminal if simple(r.get("strict_zero_C2")) is not None]
    steel=[x for x in read_csv(HERE/"原生参考端力臂与反力映射.csv") if x["axial_force_N_per_Nm"]]
    pulls=[abs(float(x["axial_force_N_per_Nm"])) for x in steel]
    vw=max(float(x["max_difference"]) for x in read_csv(HERE/"虚功参考端差分校验.csv"))
    classif=[
      dict(scheme="固定预紧弹性",demand="水平双脚共同 Pitch、卸载负载变化、无载自由平衡；轴点有符号包络",
        reference="本地反力或既有 C² 参考按同一映射单列",space="平齐与收纳最低净空，确认实际预紧空间",
        mass="弹性件与支承实测未定",assessment="现有规律未覆盖全部工况，若相同角度且载荷路径必须共同出现，固定两轴单值规律冲突"),
      dict(scheme="机械姿态补偿",demand="世界/机身/杆系参考严格区分；反求回位与单足传力独立目标",
        reference="建立双向传力支链、回传 OC/CE 力矩及回路秩",space="动态相邻区间、跨腿及 DP/CPE 空间",
        mass="实物质量和内部载荷需定义",assessment="只有参考端需求，等待机械拓扑和完整运动学证据"),
      dict(scheme="补偿与弹性组合",demand="水平保持与自由回位分开承担，仍保持被动势能",
        reference="计入两类作用反作用和叠加载荷，有限主动余量",space="C021 无实际新参考端原生边界",
        mass="单列杆件、关节、弹性元件",assessment="需根据同角与回位区间后审"),
      dict(scheme="条件接合或收纳限位",demand="避免自由平衡穿地，给定接合和脱开状态、正反顺序",
        reference="单边止挡力矩、接合冲击和支链传力必须分别闭合",space="原板体对切换轮组的扫掠；250 mm 跨腿实物待证",
        mass="止挡和承力件预算尚未分配",assessment="可用于区分相同角度不同负载状态，本轮仅反求条件"),
    ]
    tab("机械方案需求筛选矩阵.csv",classif)
    dump("专题验收与追溯.json",dict(status="complete_for_review",fixed_law_determination=
          "conditional same-angle force-allocation conflict; four-phase fixed law not validated",
          standing_count=len(s),tracked_unload_nodes=len(u),wheel_event_snapshots=len(w),air_samples=len(air)+len(ra),
          eight_terminal_inverse_pass=len(inverse_zeros),eight_terminal_C2_zero_pass=len(zero_fit),
          matched_load_cases=len(maxima),matched_load_conflicts=conflict,
          sampled_hull_zero_slack_witnesses=len(levels),budget=bill,
          input_sha256={**cfg["file_sha256"],**supplemental_hashes},resolved_scripts={p.name:digest(p) for p in HERE.glob("ank_*.py")},
          runtime=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
          CAD_updated=False,post_phase_started=False))
    title="""# Paraxis 足踝力学需求反求专题结项报告

**按正式任务书 v1.0 执行 · 2026-12-01 · 提交三方联合审核**

"""
    lines=[title,f"""现有 C² 足踝规律未覆盖本专题的四类工况。**C021 的水平站立需要补足约 {coupled_sum-need0:.3f} N·m 的两侧合计 Pitch 力矩。** 同角试验表明，在本次规定的不同配载条件下，各轴单独有交集仍可能无法同时平衡。C021 已验证的卸载前缀在末节点仍有左足余载。零载和切换只得到孤立姿态或归档对照，完整正逆切换与同一弹性规律的四工况兼容性仍待验证。

统一计算采用 15 kg、μ=0.45、CoP 留边 5 mm、5 mm 足底有限压力格及 100 kPa 数值上限，八轴持续参考 11.16 N·m，数学窗口对应 θ±10°、主动±50°。Q 定义为地面和足部自重关于原生轴正向的合力矩，接口作用于足板的力矩为 −Q。Yaw 数据为刚性锁定方向的反力矩。真实材料、硬件行程和装配承力证据保留待核。

## 站立与卸载联合力矩

C021 共点、水平站立、既有 C² 参考端映射下的有符号 Q 边界如下。各轴极值可以分别达到。联合可行性按同时约束与压力证书判定。

| 轴 | 最小至最大 Q（N·m） |
|---|---:|
"""]
    for axis,span in moments.items(): lines.append(f"| {axis} | {span[0]:.3f} 至 {span[1]:.3f} |\n")
    lines.append(f"""
相同起姿的合计 Pitch 是 **{coupled_sum:.3f} N·m**，原 C² 合计 **{need0:.3f} N·m**。水平起姿以原规律失败的结果、绕球心连线俯仰后的通过结果均重现。两种拓扑的轴点和受力分别归档。本地 CPE 与含 C² 上游反作用的参考模型分别复算，电机余量随反作用落点变化。

| 构型 | 踝轴拓扑 | 33 节点载荷复核 | 左足末端余载（N） |
|---|---|---|---:|
""")
    for q in dense:
        lines.append(f"| {q['case']} | {q['topology']} | {'33/33 且载荷连续' if q['pass_33'] and q['increment_ok'] else '未完成'} | {fmt(q['final_left_N'])} |\n")
    lines.append(f"""
C021 两种轴序都对 17 个主节点反求了逐帧时变力矩允许集。其余构型按同类五个关键节点对照。已复核路径的最后通过事件仍为 E0 后的双足减载阶段，零基末帧为 16，33 节点表为 32。8 个档案端点固定几何、左足强制零载时，即使允许等效关节力矩，满足主工况的端点也只有 **{len(inverse_zeros)} 个**。采用原 C² 规律后为 **{len(zero_fit)} 个**。C021 在同一末帧允许等效踝力矩时，最小左足余载降至 **{c021_min:.3f} N**。反侧核对使用原左右轴线与参考，属于固定姿态诊断。

{link("四工况力学逐帧表","四工况逐帧力学需求表.csv")} · {link("站立联合可行集与压力证书","水平与俯仰站立联合可行集.jsonl")} · {link("卸载联合可行集","卸载逐帧联合可行集.jsonl")} · {link("33 节点独立验收","独立加密验收.json")} · {link("左脚承载诊断","C021左足承载固定姿态诊断.csv")}

## 零载回位与足轮切换

""")
    for x in ra:
        f=x.get("free_sole")
        if not f:continue
        lines.append(f"- {x['topology']}／{x['tag']} 的局部平衡角为 Roll {f['angles_deg'][0]:.2f}°、Pitch {f['angles_deg'][1]:.2f}°，足底最低点 {f['sole_gap_mm']:.2f} mm。固定右足的单足接触复核状态为 {x.get('right_support_C2_status')}。\n")
    lines.append(f"""
零载两轴在实际重力矩与弹性势能下求平衡，并检查能量 Hessian、活动范围和净空。摆动样点能出现局部恢复的平衡角。离地与再落脚前试案仍有过低姿态，表明角域、回位和承载须联合。现存结果未覆盖回位时长、阻尼、冲击或实际止挡。

| C021 共点切换事件 | 几何残差（mm） | 压力与等效轴矩可行支持方向 | 原 C² 平衡 | 保持足板姿态的最低净空（mm） |
|---|---:|---:|---|---:|
""")
    for x in w:
        if x["case"]!=PRIMARY or x["topology"]!=TOPO[0]:continue
        r=x.get("pressure_and_torque_polytope",{}).get("C2_remote",{})
        ss=sum(z["status"]==0 for z in r.get("support",[]))
        lines.append(f"| {x['event']} | {fmt(x['geometry'].get('max_contact_gap_mm'))} | {ss}／{len(r.get('support',[]))} | {r.get('archived_C2',{}).get('status','—')} | {fmt(min(x.get('foot_lowest_mm',[0.])))} |\n")
    lines.append(f"""
首主轮零载及首辅轮零载得到几何定姿，现行主工况的静力可行集未取得。首辅轮正载与 450 mm 四轮各辅轮 ≥10 N 有孤立等效轴矩配载供比较。C021 首辅轮正载定姿在主工况最少需 **{isolated_min_A:.3f} N**，固定在 5 N 时无解。450 mm 端点强制保持当前脚板姿态时最低净空超过 20 mm、低于 39 mm，原 C² 自由回位试算会穿地。假设本地 CPE 止挡保持原脚掌姿态，并保留上游弹性反作用时，450 mm 终点的数值八轴峰值为 **{max_stow:.3f} N·m**。轮／板有限圆柱代理在收纳样点上的最小有符号净距为 **{wheel_proxy:.3f} mm**。止挡支承、装拆和轮组相邻帧仍待核查。C021 的事件之间及反向没有连续力学见证。N0372 的 394 mm C² 与 450 mm 理想水平历史标签保留，原生实体证据按当时件对与扫掠区间引用。

{link("零载逐姿态","零载回位逐姿态.jsonl")} · {link("抬摆与再落脚代表姿态","抬脚摆动再落脚代表姿态.jsonl")} · {link("切换逐事件载荷","切换候选逐事件.jsonl")} · {link("精确接载与收纳反力","切换精确配载与收纳反力.jsonl")} · {link("远端弹性与本地止挡","远端弹性与本地止挡分账.jsonl")} · {link("足板／轮组代理","C021收纳板轮净距代理.csv")} · {link("正逆历史证据索引","正逆切换证据索引.csv")} · {link("历史原生件对","历史原生同帧件对与净距.csv")} · {link("C021 解析扫掠索引","候选零载与切换扫掠索引.csv")}

## 同角交集、被动规律及参考端

C021 在同一姿态对比原左足载荷与增加 12 N 的载荷工况，逐组保持角度、足轴点、支撑、压力、摩擦及持续力矩约束。**{conflict}／{len(maxima)} 组完成联合判定的配载对照没有共同四轴力矩。** 两个工况各自保有接触解。对第 0 和 16 帧的单轴投影复算，重叠宽度最小为 **{lower_1d:.3f} N·m**。临界四轴最小放松量为 **{fmt(max((x[0] for x in maxima),default=None))} N·m**，已扣除 0.020 N·m 数值带。其物理来源之一是跨 250 mm 轨距搬移 12 N 会改变两足合计 Roll 力矩约 3 N·m。这证明在必须覆盖这对同角配载时，固定单值规律无法兼容。自然动作能否选择别的载荷或通过机构参考分辨工况，仍由路径与真实支链证据判断。

跨帧先做 0.25° 近邻筛选，再对 C021 两种拓扑的代表姿态投影到相同单轴或 Roll–Pitch 角对，临界匹配容差为 0.002°。跨构型精确角度投影有 **{len(matches)}** 组可判定，其中 **{match_overlap}** 组对应脚的受检单轴或两轴可行集有交点。同角悬空额外检查有独立标签。全节点有限压力支持解构成凸内近似，再以同一非负轴刚度或对角占优的耦合刚度回代，包含相邻法向／切力连续约束。出现正松弛时，只能排除本次所用有限见证凸包与该函数族的组合，未完成四工况的全局不可行证明。在容差之外，水平 E0 与 17 节点回代的最小已知松弛为 **{fmt(min(transfer_fit))} N·m**。再纳入有配载的孤立轮式定姿，松弛为 **{fmt(min(wheel_fit))} N·m**。零松弛的内近似试案数为 **{len(levels)}**。这些轮式定姿仍有悬空脚力矩需求，连续路线未接通。完整压力原问题的限时结果及部件反作用设定分开记录。

参考端按 C² 微分映射推回主动轴，解析导数与中心差分的最大差 **{vw:.2e}**。原生 N0372 的 OC／CE 参考端采用两力杆方向估算，对可辨识力臂的样点每 1 N·m 对应约 **{min(pulls):.1f}～{max(pulls):.1f} N** 轴向内力。实际 C021 锚点、截面和安装仍待定义。选择真实参考端时须同时满足关节峰值、双向内力、局部轴座载荷和跨腿扫掠。

{link("同角载荷交集","同角可行集交集.jsonl")} · {link("单轴交集裕量","同角单轴交集裕量.csv")} · {link("近角精确投影","同角异构型投影.jsonl")} · {link("同角悬空必要力矩","同角承载与悬空必要扳手.jsonl")} · {link("完整压力回代试验","固定弹性规律回代.jsonl")} · {link("连续固定规律保守回代","连续固定规律保守回代.jsonl")} · {link("参考端力臂与反力","原生参考端力臂与反力映射.csv")}

## 质量敏感性与审核停点

14／13／12 kg 分为统一缩放和固定 6.24 kg 电机、从剩余机身质心扣除质量两组。统一缩放改变所有重量和重力广义力，弹性预紧、摩擦与动作门槛保持统一。第二组保留足板、杆件、电机、主辅轮重量，并重算整机质心。扣除位置的分布是数量预算假设，与实物可实现惯量和称重证据分列。按同姿态计算，减重对真实踝轴平衡和接触载荷的影响不必单调。

""")
    for r in mc:
        if r["case"]==PRIMARY and r["topology"]==TOPO[1] and r["event"]=="unload_last":
            lines.append(f"- {r['mass_kg']:.0f} kg，{r['method']}，C021 14 mm 固定末帧的 C² 最小左足力为 {fmt(r['C2_left_N'])} N，状态 {r['C2_status']}。\n")
    lines.append(f"""
本专题求解 **{bill['used']:,}／3,000 次**，累计第六轮 **{bill['total_R6']:,}／24,000 次**。各包上限、失败调用及达到求解时限的情况均分项登记。站立工作包用满后，独立复核包按原授权补齐 N0372 代表工况。保留额外限制，包括 C021 的完整逆向接续、实体空间、脚板和参考支链真实参数。R6-2／R6-2A 原结论及 0 晋级保持原档。本专题完成即停，提交联合审核。

{link("质量敏感性","质量敏感性对照.csv")} · {link("机械方案筛选矩阵","机械方案需求筛选矩阵.csv")} · {link("轴与坐标字典","踝轴与坐标字典.json")} · {link("验收和预算","专题验收与追溯.json")} · {link("调用合并","总调用合并.jsonl")} · {link("复跑说明","复跑说明.md")}
""")
    howto()
    with (HERE/"Paraxis_足踝力学需求反求专题结项报告.md").open("x",encoding="utf-8") as f:f.write("".join(lines))
    print("Completed",bill["used"],bill["total_R6"],len(maxima),conflict,flush=True)


if __name__=="__main__":
    main()