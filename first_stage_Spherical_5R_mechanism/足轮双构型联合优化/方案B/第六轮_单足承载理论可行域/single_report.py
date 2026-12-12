"""Read-only synthesis of all authorized single-support evidence."""
from importlib.metadata import version
from collections import defaultdict
import re

from single_core import *


PRIMARY_FILES=("C021端点逐案.jsonl","C021有限压力端点.jsonl")
TRACK_FILES=("C022端点逐案.jsonl","C022有限压力端点.jsonl")
CHANNELS=("正向 X","侧向 Y","竖向 Z")
RESULT="Paraxis_单足承载理论可行域专项结项报告.md"


def url(label,p):
    return f"[{label}](<{(HERE/p).resolve().as_posix()}>)"


def accept_row(row):
    return row.get("accepted",False)


def take(entries,case_id,key):
    return next(r for r in entries if r["case_id"]==case_id and r["witness"]==key)


def numeric(v,digits=3):
    return "—" if v is None else f"{v:.{digits}f}"


def coverage_tables():
    result=[]
    all_trials=[]
    for files in (PRIMARY_FILES,TRACK_FILES):
        used=Counter()
        for file in files:
            for rec in n.readl(HERE/file):
                key=rec["start"]["key"]
                info=rec["coverage"]
                count=info.get("iterations",info.get("partial_iterations",0))
                start_count=used[key]
                used[key]+=count
                allowed=rec["case_id"]!=IDS[0] or used[key]<=160
                source=rec["start"]["source"]
                lr=[r for r in rec["trials"] if not r["target_zero"] and accept_row(r)]
                zero=[r for r in rec["trials"] if r["target_zero"] and accept_row(r)]
                best=min(zero,key=lambda r:r["peak_Nm"],default={})
                result.append(dict(case_id=rec["case_id"],stage=file,seed=key,source=source,
                            left_floor_mm=1000*rec["start"].get("left_sole_clearance_m",0.),
                            outer_iterations_this_record=count,cumulative_before=start_count,
                            cumulative_after=used[key],iteration_limit_applied=160,
                            included_in_primary_conclusions=allowed,
                            number_trials=len(rec["trials"]),solver_status=info.get("optimizer_status",info.get("partial_optimizer_status")),
                            objective_samples=info.get("objective_evals",info.get("evaluation_count",info.get("partial_evals"))),
                            result_codes=[r["status"] for r in rec["trials"]],
                            best_zero_peak_Nm=best.get("peak_Nm"),critical_axis=best.get("critical_axis"),
                            min_left_N=min((r["foot_load_N"][0][2] for r in lr),default=None)))
                for i,trial in enumerate(rec["trials"]):
                    all_trials.append(dict(file=file,case_id=rec["case_id"],seed=key,i_within_trial=i,
                                      iteration_compliant=allowed,**trial))
    rows("初值与搜索覆盖.csv",result)
    rows("端点余载与失败姿态索引.csv",all_trials)
    return result,all_trials


def plots(gate,mass):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    e=gate["results"]
    ground=take(e,IDS[0],"ground")
    air=take(e,IDS[0],"air")
    dual=take(e,IDS[0],"partial")
    c22=take(e,IDS[1],"ground")
    fig,ax=plt.subplots(1,2,figsize=(12.5,4.5),layout="constrained")
    bars=np.arange(8)
    for i,(label,entry,color) in enumerate((("C021 / right foot",ground,"#2e5a91"),
            ("C021 / partial unloading",dual,"#199085"),("C022 / right foot",c22,"#a86736"))):
        ax[0].bar(bars+.25*(i-1),entry["torques_Nm"],width=.24,label=label,color=color)
    for line in (-CAP,CAP):ax[0].axhline(line,lw=1,color="#ad2d3d",ls="--")
    ax[0].set_xticks(bars,AXES,rotation=35,ha="right")
    ax[0].set_ylabel("Signed motor output torque (N·m)")
    ax[0].set_title("15 kg pressure LP witnesses")
    ax[0].legend(fontsize=8)
    body=np.asarray(ground["geometry"]["stance_reference_m"])[1,:2]
    for label,entry,marker,c in (("Touch at zero load",ground,"x","#141b2a"),("Left foot +5 mm",air,"D","#edbd47")):
        cp=(np.asarray(entry["CoP_world_m"][1])[:2]-body)*1000
        ax[1].scatter(*cp,label=label,marker=marker,s=52,color=c,zorder=4)
    cells=ground["pressure_and_traction_certificate"]
    p=np.array([c["point_m"] for c in cells if c["side"]==1])[:,:2]
    f=np.array([c["force_N"][2] for c in cells if c["side"]==1])
    ax[1].add_patch(Rectangle((-150,-50),180,100,edgecolor="#8290a4",facecolor="none"))
    ax[1].add_patch(Rectangle((-145,-45),170,90,edgecolor="#8290a4",facecolor="none",ls="--"))
    sc=ax[1].scatter(*((p-body)*1000).T,c=f*40,cmap="Blues",vmin=0,vmax=100,s=15,marker="s")
    fig.colorbar(sc,ax=ax[1],label="Normal pressure (kPa)",shrink=.72)
    ax[1].set(xlim=(-156,36),ylim=(-56,56),aspect="equal",xlabel="Foot-local forward (mm)",
              ylabel="Foot-local lateral (mm)",title="C021 right sole and active pressure cells")
    ax[1].legend(loc="upper right",fontsize=8)
    fig.savefig(HERE/"单足力矩与足底压力.png",dpi=170)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.8,4.0),layout="constrained")
    colors={"body_only":"#315c9a","uniform":"#27917e"}
    for method,tag in (("body_only","Chassis-only mass reduction"),("uniform","Uniform scaling")):
        for stage,marker,style in (("same_geometry","o","--"),("bounded_reselect","s","-")):
            scene=[q for q in mass if q["event"]=="ground" and q["stage"]==stage and q["method"]==method
                   and q["single"]["accepted"]]
            if method=="uniform":
                scene+=([q for q in mass if q["event"]=="ground" and q["total_kg"]==15.] if stage=="same_geometry" else [])
            scene.sort(key=lambda q:q["total_kg"])
            ax.plot([q["total_kg"] for q in scene],[q["single"]["peak_Nm"] for q in scene],marker=marker,
                    ls=style,color=colors[method],label=tag+(" / same pose" if stage=="same_geometry" else " / reselected"))
    ax.axhline(CAP,lw=1,color="#ad2d3d",label="11.16 N·m continuous reference")
    ax.set(xlabel="Whole-system mass (kg)",ylabel="Single-support peak motor torque (N·m)",
           xticks=[12,13,14,15],title="C021 right-foot support at reduced mass")
    ax.grid(axis="y",alpha=.2)
    ax.legend(fontsize=8,loc="upper left")
    fig.savefig(HERE/"质量敏感性.png",dpi=170)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(11.8,3.3),layout="constrained")
    ax.set(xlim=(0,12),ylim=(0,3.5));ax.axis("off")
    box=dict(boxstyle="round,pad=.54",facecolor="#ebf1f6",edgecolor="#8191a7")
    nodes=[(1.11,"Pressure cells\nand sole weight"),(3.55,"Offset Roll / Pitch axes\nand locked Yaw"),
           (5.95,"CPE\nresultant wrench at E"),(8.30,"Planar five-bar\nlocal Jacobian"),(10.83,"Spherical 5R\neight motor shafts")]
    for x,label in nodes:
        ax.text(x,2.25,label,ha="center",va="center",bbox=box,fontsize=10)
    for (x,_),(y,_) in zip(nodes,nodes[1:]):
        ax.annotate("",xy=(y-1.05,2.25),xytext=(x+1.00,2.25),arrowprops={"arrowstyle":"->","color":"#24587e"})
    ax.annotate("Equal and opposite force and moment",
                xy=(3.55,1.84),xytext=(5.4,.80),ha="center",
                arrowprops={"arrowstyle":"->","connectionstyle":"arc3,rad=-.26","color":"#24587e"},fontsize=9)
    ax.text(6,3.25,"Local ankle load transfer · no independent outside reaction",ha="center",weight="bold")
    fig.savefig(HERE/"理想踝轴本地反作用示意.png",dpi=165)
    plt.close(fig)


def main():
    regs=n.read_json(HERE/"执行登记与输入指纹.json")
    replay=n.read_json(HERE/"输入回归与E0验收.json")
    gate=n.read_json(HERE/"关口I与独立复核_审计后.json")
    mass0=n.read_json(HERE/"质量与部件分账.json")
    mass1=n.read_json(HERE/"质量分账_审计后余载.json")
    mass=[r for r in mass0 if r["event"]!="partial"]+mass1
    assert all(n.digest(Path(p))==h for p,h in regs["sources"].items())
    coverage,all_trials=coverage_tables()
    actual=logs()
    counts=Counter(x["package"] for x in actual)
    assert all(counts[k]<=v for k,v in LIMITS.items()) and len(actual)<=2200
    assert not gate["physical_gate_open"] and counts["path"]==0
    for log in dict.fromkeys(x["log"] for x in actual):
        a=[x["call"] for x in actual if x["log"]==log]
        assert a==list(range(1,len(a)+1))
    Ledger_total=len(actual)+PREVIOUS_CALLS
    for i,entry in enumerate(actual,1):emit("合并调用账.jsonl",dict(specialty_call=i,cumulative_R6=i+PREVIOUS_CALLS,**entry))
    retention=n.read_json(PREVIOUS/"结项结果_SHA256.json")["artifacts"]
    assert all(n.digest(PREVIOUS/name)==value for name,value in retention.items())
    all_g=gate["results"]
    assert all(x["accepted"] and x["virtual_work"]["max_virtual_work_difference_Nm"]<1e-6 for x in all_g)
    wg=take(all_g,IDS[0],"ground"); wa=take(all_g,IDS[0],"air"); wp=take(all_g,IDS[0],"partial")
    cg=take(all_g,IDS[1],"ground"); cp=take(all_g,IDS[1],"partial")
    axis_summary=[
        "foot_load_N","ideal_on_foot_axis_Roll_Pitch_Yaw_Nm","reaction_on_CPE_at_axes_Nm","CPE_on_foot_force_N",
        "foot_on_CPE_force_at_E_N","foot_on_CPE_moment_at_E_Nm","torques_Nm","motor_gravity_at_nominal_E_Nm",
        "motor_foot_gravity_transfer_Nm","motor_ground_force_at_E_Nm","motor_ground_couple_about_E_Nm",
        "foot_ground_axis_moment_Nm","foot_gravity_axis_moment_Nm","CoP_world_m","margins"]
    traces=[]
    for q in [*replay["standing"],*all_g]:
        g=q["geometry"]
        traces.append(dict(case_id=q["case_id"],witness=q.get("witness","E0"),body_pose=q["pose"],
                           angles_deg=g["ankle_intrinsic_deg"],axes_world=g["ankle_axes_world"],
                           axis_origin_m=g["ankle_origins_m"],peak_Nm=q["peak_Nm"],critical=q["critical_axis"],
                           **{k:q[k] for k in axis_summary}))
    rows("端点踝轴反力与八轴力矩分项.csv",traces)
    massrows=[dict(stage=q["stage"],event=q["event"],total_kg=q["total_kg"],method=q["method"],
             chassis_kg=q["mass_ledger"]["chassis_remainder_kg"] if q["mass_ledger"] else None,
             joint_motors_kg=q["mass_ledger"]["installed_joint_motors_kg"] if q["mass_ledger"] else None,
             optimum_Nm=q["single"].get("peak_Nm"),status=q["single"]["status"],
             minimum_left_N=((q["partial"] or {}).get("foot_load_N",[[None,None,None]])[0][2]))
             for q in mass]
    rows("质量与固定姿态对照.csv",massrows)
    rows("质量逐部件分账.csv",[dict(stage=q["stage"],event=q["event"],total_kg=q["total_kg"],
             method=q["method"],**part) for q in mass if q["mass_ledger"] for part in q["mass_ledger"]["parts"]])
    write("阶段II停点.json",dict(status="not_started",reason="15 kg endpoint fails continuous limit in finite bounded search",
                nodes_computed=0,frames17=None,frames33=None,path_calls=counts["path"],unused_allowance=LIMITS["path"]))
    excluded=[q for q in coverage if not q["included_in_primary_conclusions"]]
    audit=dict(excluded=excluded,maximum_approved_per_initial_guess=160,
               true_calls_retained=True,rule="The rejected start keeps the first in-budget zero attempt and eligible fixed results. Trajectories from its over-budget sequence are excluded.",
               replay_and_mass_stale_flags={"关口I与独立复核.json":"before audit; includes excluded 3.899 N",
                   "质量与部件分账.json":"partial event before audit; only other events quoted",
                   "质量分账_审计后余载.json":"accepted representative pose"})
    write("初值迭代审计.json",audit)
    plots(gate,mass)
    fd=max(r["virtual_work"]["max_virtual_work_difference_Nm"] for r in [*all_g,*replay["standing"]])
    result={
        "start":"15 kg horizontal E0 verified", "endpoints_15kg_pass":0,
        "path":"not launched at closed gate I", "whole_robot_promotions":0,
        "C021_ground_peak_Nm":wg["peak_Nm"],"C021_air_peak_Nm":wa["peak_Nm"],"C021_left_remaining_N":wp["foot_load_N"][0][2],
        "C022_ground_peak_Nm":cg["peak_Nm"],"C022_left_remaining_N":cp["foot_load_N"][0][2],
        "max_virtual_work_difference_Nm":fd,
        "model_input_fingerprints":regs["sources"],
        "implementation_fingerprints":{p.relative_to(HERE).as_posix():n.digest(p) for p in HERE.rglob("single*.py")},
        "runtime":{v:version(v) for v in ("numpy","scipy","matplotlib")},
        "calls":dict(used=len(actual),by_package={key:counts[key] for key in LIMITS},
                       by_status=Counter(str(x["status"]) for x in actual),base=PREVIOUS_CALLS,cumulative=Ledger_total),
        "iteration_audit":audit,"CAD_verified_here":False}
    write("验收与追溯.json",result)
    write_text_report(replay,gate,mass,result)




def write_text_report(replay,gate,mass,res):
    ex=gate["results"]
    g=take(ex,IDS[0],"ground"); a=take(ex,IDS[0],"air"); t=take(ex,IDS[0],"partial")
    v=take(ex,IDS[1],"ground"); u=take(ex,IDS[1],"partial")
    delta=res["C021_ground_peak_Nm"]-CAP
    m0=replay["standing"][0]
    mir=t["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]
    old=replay["prior_concept_replays"]
    note=f"""# Paraxis 单足承载理论可行域专项结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

固定 C021、15 kg、原球面参数和数学角窗。右脚独立承载 147.15 N 的静力姿态已获得并独立复核。**左趾足底触地零载最低已知八轴峰值为 {g['peak_Nm']:.3f} N·m，超过持续参考 {delta:.3f} N·m。左脚离地 5 mm 的代表端点峰值为 {a['peak_Nm']:.3f} N·m，也未通过。** 因此关口 I 关闭，17／33 节点连续卸载停止在启动前，整机仍为 **0 晋级**。本报告给出有限搜索内的最小已知缺口。

## 1. 输入回归与传力模型

C021、C022 的 800 mm 水平平齐站姿均通过，四个初始 θ 均为 90°。C021 峰值 **{m0['peak_Nm']:.3f} N·m**，同一模型重验了水平起点和所有端点。模型沿用 μ=0.45 八面内接摩擦锥、原 180 × 100 mm 足板、5 mm 有限面积网格和 100 kPa 数值压力上限。CoP 边界留 5 mm，触地点不滑移。轮组保持离地，四轮反力均为零。脚踝采用 14 mm Roll-first 与锁定 Yaw。数学窗为主动 ±50°、θ=90°±10°，编码器零位、实机限位和承载能力继续未知。

理想关节的反力来源于地面压力、切向牵引和脚板自重。先将这些载荷转换为 E 点合力和合矩，再分别移到实际 Roll、Pitch、Yaw 轴点投影。鞋板所需保持力矩与回传 CPE 的有符号轴矩互为反向。E 点完整扳手只映射一次，经下部五杆的平动和转动雅可比以及两组球面电机映射传到八轴。关节力矩分项同时保存了名义重力、鞋板重力臂修正、E 点接触力和接触反力偶。真实力矩需由轴座及支承承担。独立虚功差分最大误差 **{res['max_virtual_work_difference_Nm']:.2e} N·m**。

按前序概念原质量和远端反作用回归，B2 同姿态得到 **{old[0]['original_physical']['forces_N'][0][0][2]:.3f} N** 左脚余载，放开本地踝轴后仍有 **{old[0]['original_ablation']['forces_N'][0][0][2]:.3f} N**。C2 复核为 **{old[1]['original_physical']['forces_N'][0][0][2]:.3f} N**，放开后为 **{old[1]['original_ablation']['forces_N'][0][0][2]:.3f} N**。两组历史结果各自保留概念的 OC 参考端反力和新增质量。

{url('基线与历史回归','输入回归与E0验收.json')} · {url('本地反作用图','理想踝轴本地反作用示意.png')} · {url('端点轴矩及八轴分项','端点踝轴反力与八轴力矩分项.csv')}

## 2. 固定 15 kg 的单足端点与最小余载

| 构型及接触 | 左脚法向力（N） | 峰值（N·m） | 临界轴 | 持续参考差额（N·m） |
|---|---:|---:|---|---:|
| C021 左脚刚触地、零载 | 0.000 | {g['peak_Nm']:.3f} | {g['critical_axis']} | +{g['peak_Nm']-CAP:.3f} |
| C021 左脚离地 5 mm | 0.000 | {a['peak_Nm']:.3f} | {a['critical_axis']} | +{a['peak_Nm']-CAP:.3f} |
| C021 双足、限制 11.16 N·m | **{t['foot_load_N'][0][2]:.3f}** | {t['peak_Nm']:.3f} | {t['critical_axis']} | 0.000 |
| C022 左脚刚触地、零载 | 0.000 | {v['peak_Nm']:.3f} | {v['critical_axis']} | +{v['peak_Nm']-CAP:.3f} |
| C022 双足、限制 11.16 N·m | {u['foot_load_N'][0][2]:.3f} | {u['peak_Nm']:.3f} | {u['critical_axis']} | 0.000 |

C021 零载触地端点右脚的合力约为 (0, 0, 147.15) N。右脚理想 Roll／Pitch／Yaw 力矩分别为 **{', '.join(numeric(q) for q in g['ideal_on_foot_axis_Roll_Pitch_Yaw_Nm'][1])} N·m**，Yaw 为锁定反力。在 11.16 N·m 余载端点，左脚三分力为 **({', '.join(numeric(q) for q in t['foot_load_N'][0])}) N**，两侧理想轴矩分别为 **({', '.join(numeric(q) for q in mir[0])})** 和 **({', '.join(numeric(q) for q in mir[1])}) N·m**。该工况的摩擦、CoP 及承压均有达到约束边缘的分量。

仅用 5 mm CoP 留边构造的首轮候选把 CoP 推到后端 −145 mm，有限压力 LP 判为不可行。加入网格的有限,单元压力后，触地零载见证的右足 CoP 约为 **({1000*g['CoP_world_m'][1][0]:.3f}, {1000*(g['CoP_world_m'][1][1]-.125):.3f}) mm**（足板局部），CoP 留边后的剩余裕量 **{g['margins']['CoP_mm']:.3f} mm**，局部压力达到 100 kPa。触地点零载解的最小主动角裕量 **{g['margins']['active_deg']:.6f}°**，θ 裕量 **{g['margins']['theta_deg']:.3f}°**。最低轮组间隙约 **{g['margins']['wheel_off_mm']+.05:.3f} mm**。已验证端点的闭环和传动数值检查通过。C021 触地零载解达到 860 mm 高度与机身偏航搜索边界。有限运动域、分支选择、压力边缘及主动角裕量限制了结果外推。

### 搜索覆盖与验收停点

C021 登记 8 个不同初值（B2、C2、R6-2A 和预先登记扰动），含 7 个触地边界初值和 1 个 5 mm 离地初值；C022 用 3 个初值对照。机身 x／y 范围分别为 [−280, 300]／[−350, 350] mm，O 高 [640, 860] mm，古典欧拉坐标的 Roll／Pitch／Yaw 范围分别为 ±0.52／±0.26／±0.12 rad。保持归档下部闭环根与上部装配分支，Yaw 取最接近归档中立位的锁定根。数值奇异筛查使用下部传动正弦 ≥0.012、球面主动映射最小奇异值 ≥0.001。采样外的硬件干涉和动态可执行性仍待证实。

以单足静力平衡给出的精确竖直合力和 CoP 作为外层求解，再独立用有限承压 LP 检查。端点采用 HiGHS 内点法生成，再以对偶单纯形重建压力方程和复核门槛。无严格端点时，余载以双足 LP 最小化左脚法向力，采用同姿态及有限局部重选。几何不闭合、压力矩阵不可行、触及数值迭代限额分别保留。可认证的单足见证均超过 11.16 N·m，预算未转移至其他包，路径包消耗 **0** 次。

**执行审计。** S6 的余载预筛在初次端点估计用去 38 步后，又迭代 160 步，超过同一初值累计 160 步上限。该次超限以及沿此流程的后续结果均保留在原始日志，主结论剔除了由此得到的 3.899 N，改为复核合规的 **{t['foot_load_N'][0][2]:.3f} N**。脚本已在余载预筛前扣减已用迭代数；未重跑超限序列。全部实际求解依然计入专项及第六轮账。

{url('独立验收与压力见证','关口I与独立复核_审计后.json')} · {url('初值覆盖','初值与搜索覆盖.csv')} · {url('端点与失败索引','端点余载与失败姿态索引.csv')} · {url('迭代审计','初值迭代审计.json')} · {url('阶段 II 停点','阶段II停点.json')} · {url('力矩与压力图','单足力矩与足底压力.png')}

## 3. 质量敏感性

| 质量（kg） | 按原最优触地姿态仅减少机身余量（N·m） | 机身减重后有限端点重选（N·m） | 统一缩放后有限端点重选（N·m） | 机身余量（kg） |
|---:|---:|---:|---:|---:|
"""
    ground=[q for q in mass if q["event"]=="ground"]
    for total in (15.,14.,13.,12.):
        fixed=next(q for q in ground if q["stage"]=="same_geometry" and q["method"]=="body_only" and q["total_kg"]==total)
        re={q["method"]:q["single"].get("peak_Nm") for q in ground if q["total_kg"]==total and q["stage"]=="bounded_reselect"}
        note+=f"| {total:.0f} | {numeric(fixed['single'].get('peak_Nm'))} | {numeric(re.get('body_only'))} | {numeric(re.get('uniform'))} | {numeric(fixed['mass_ledger']['chassis_remainder_kg'])} |\n"
    calls=res["calls"]
    note+=f"""
保留八台关节电机 **6.24 kg**、原轮组和杆件的机身减重模型下，14 kg 最好已知峰值仍高于持续参考，13 和 12 kg 分别获得复核通过的孤立端点。统一缩放同时改变足板、连杆、轮组、电机和机身重力项，仅用于数学量级对照。每个部件的点质量质心、重力以及关于整机质心的平行轴惯量另列，机身余量来自预算，真实部件自转惯量仍待核实。两个低质量点的路径均未启动，15 kg 的挡关结论保持有效。

{url('质量、质心和两种模型','质量与固定姿态对照.csv')} · {url('逐部件分账','质量逐部件分账.csv')} · {url('质量敏感性图','质量敏感性.png')}

## 4. 停点

本专项实际使用 **{calls['used']}／2,200** 次，累计 **{calls['cumulative']:,}／24,000**。逐次包含初始化后的求解、内外层优化和不合格结果。通过的数学见证仍需回读同帧结构空间、轴座承载和实体角窗。后续若反求机械足踝，左右机构可在镜像局部坐标共用轴序、刚度、预紧和中立位，按力矩方向映射核对已归档的原始需求。现停在三方联合审核。

{url('机读验收与追溯','验收与追溯.json')} · {url('逐次调用账','合并调用账.jsonl')} · {url('复现说明','复现说明.md')} · {url('文件指纹','结项结果_SHA256.json')}
"""
    (HERE/RESULT).write_text(note.replace("左趾足底","左脚足底").replace("有限,单元","有限单元").replace("挡关结论","关口结论").replace("古典欧拉","欧拉"),encoding="utf8")


def reproduce():
    (HERE/"复现说明.md").write_text("""# 复现说明

- 在方案 B 目录下新建独立目录，保留原有各轮只读依赖。Python 运行环境详见《验收与追溯.json》。建议 OPENBLAS_NUM_THREADS、OMP_NUM_THREADS 均设为 1，所有搜索以确定性初值启动。
- 精确重建本次报告时，复制本次原始求解数据、登记、账、审计后复核和脚本至同级干净目录，运行 single_report.py。该脚本只汇总数据与校验，不发出求解调用。
- 复算候选探索：`python -X utf8 -B -c "import single_core; single_core.register()"`，然后依次运行 single_replay.py、single_endpoint.py primary、single_pressure.py primary、single_endpoint.py track、single_pressure.py track。复算入口现含累计迭代保护，输出可能不同于留档的首次试案。新增计算遵照对应批准的阶段和账本。
- 本次留档原始版本保留供审计。审计前的 3.899 N 和对应质量余载数据留原档，正式结论只引用审计后的独立复核和审计后减重数据。运行报告并不依赖重新启动路径包。归档中的原异常或失败记录继续计入账本。
- 推导采用空间力平衡和 CPE 参考点 E，把每个有限单元接触力与鞋板自身重力形成的力偶传回上部。定姿复核模型与压力网格细节由输入指纹锁定。图中的近满载压力是一个数值分配见证。
""",encoding="utf8")


if __name__=="__main__":
    main()
    reproduce()
    manifest={p.relative_to(HERE).as_posix():n.digest(p) for p in HERE.rglob("*")
              if p.is_file() and p.name!="结项结果_SHA256.json" and "__pycache__" not in p.parts}
    write("结项结果_SHA256.json",manifest)
    print(f"Verified {len(manifest)} artifact fingerprints; report complete.")

