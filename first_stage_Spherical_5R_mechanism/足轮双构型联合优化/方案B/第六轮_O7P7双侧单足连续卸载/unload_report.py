"""Generate the review bundle from saved witnesses, with no new solves."""
import csv
import platform
from itertools import chain
from pathlib import Path
import re
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy
from unload_model import *
from unload_path import measure
from unload_diagnostics import final_paths, effective

REPORT="Paraxis_O7P7双侧单足连续卸载及足踝沿途需求专项结项报告.md"


def csv_file(filename, records):
    assert records
    n.tab(HERE/filename, records)


def all_checks(path):
    core=effective(path)
    for prefix in ("_65点解析续接复核.json","_局部离地加密解析续接.json","_离地加密解析续接.json"):
        file=HERE/(path["id"]+prefix)
        if file.is_file():
            for row in read(file):
                if not row["accepted"]:
                    continue
                case=row["row"]
                stage="lift_extra" if "离地" in prefix else "C65_extra"
                node=2*row["index"]+1
                core.append(dict(case,stage=stage,node=node,s=sum(row["interval"])*.5,
                    geometry="O7P7",path_id=path["id"],side=path["side"]))
    return core


def numeric_check(pt, common, path):
    if not pt["accepted"]:
        return
    g=pt["state"]
    k=support(path["side"])
    u=1-k
    grid=np.array(pt["pressure_grid_N"])
    force=np.array(pt["foot_load_N"])
    pitch=np.array(pt["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
    angle=np.array(g["motor_angles_deg"])
    local=np.array(g["angles_deg"])
    expected=np.array(common["state"]["stance_reference_m"])
    expected[u,2]+=pt["lift_m"]
    assert np.max(abs(expected-g["stance_reference_m"]))<1.e-9
    assert np.max(abs(np.array(common["sole_orientation_world"])-pt["sole_orientation_world"]))<1.e-9
    assert g["ankle_closure_mm"]<=.05+1.e-9 and np.min(g["W_A_floor_mm"])>.05-1.e-6
    assert max(abs(local[:,0]))<=30.+1.e-7 and max(abs(local[:,2]))<=.05+1.e-7
    assert max(abs(force.sum(axis=0)-[0.,0.,TOTAL]))<=1.e-5
    assert (pt["force_error_N"]<=1.e-5 and pt["moment_error_Nm"]<=1.e-6 and
            pt["virtual_work"]["combined_peak_error_Nm"]<1.e-6)
    assert abs(grid.reshape(2,CELLS,3).sum(axis=1)-force).max()<=1.e-7
    assert grid[:,2].min()>=-1.e-7 and np.max(grid[:,2]*40.)<=80.+1.e-6
    assert np.max(abs(pitch[:,1]))<=16.+1.e-7 and pt["peak_Nm"]<=11.16+1.e-7
    assert np.max(abs(angle))<=49.+1.e-7
    assert np.max(abs(np.array(g["theta_phi_deg"])[...,0]-90.))<=10.+1.e-7
    assert pt["margins"]["CoP_mm"]>=-1.e-5
    if pt["zero"]:
        assert max(abs(force[u]))<=1.e-5 and max(abs(grid[u*CELLS:(u+1)*CELLS]).ravel())<=1.e-5
        assert abs(force[k,2]-TOTAL)<1.e-5
    assert abs(g["foot_lowest_mm"][u]-1000.*pt["lift_m"])<1.e-6
    assert abs(g["foot_lowest_mm"][k])<1.e-6


def frame_row(r):
    g=r["state"]
    return dict(geometry="O7P7",path=r["path_id"],support=r["side"],stage=r["stage"],node=r["node"],s=r["s"],
        event="lift_5mm" if abs(r["lift_m"]-.005)<1.e-8 else "lifting" if r["lift_m"]>0. else
              "zero_load_ground" if r["zero"] else "common_E0" if r["node"]==0 else "dual_contact",
        body_pose_m_rad=g["body_pose"],foot_reference_world_m=g["stance_reference_m"],
        ankle_angles_deg=g["angles_deg"],ankle_pivots_m=g["ankle_origins_m"],ankle_axes_world=g["ankle_axes_world"],
        ankle_Roll_Pitch_Yaw_Nm=r["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
        ground_force_world_N=r["foot_load_N"],ground_moment_at_E_Nm=r["ground_moment_about_E_Nm"],
        cop_world_m=r["CoP_world_m"],CoM_world_m=g["COM_m"],drive_angle_deg=g["motor_angles_deg"],
        drive_names=r["motor_axis_names"],drive_net_Nm=r["torques_Nm"],drive_peak_Nm=r["peak_Nm"],
        theta_phi_deg=g["theta_phi_deg"],foot_lowest_mm=g["foot_lowest_mm"],wheel_W_A_clearance_mm=g["W_A_floor_mm"],
        CPE_reaction_axis_Nm=r["reaction_on_CPE_at_axes_Nm"],
        foot_on_CPE_at_E_force_N=r["foot_on_CPE_force_at_E_N"],foot_on_CPE_at_E_moment_Nm=r["foot_on_CPE_moment_at_E_Nm"],
        area_active_mm2=r["active_pressure_area_mm2"],**r["margins"])


def max_component(seq,name,axis):
    out=[]
    for f in seq:
        a=np.array(f["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,axis]
        for k,val in enumerate(a):
            out.append((abs(val),f,k,val))
    peak,f,k,val=max(out,key=lambda r:r[0])
    same=frame_row(f)
    return dict(component=name,abs_peak_Nm=peak, signed_peak_Nm=val, ankle=("L","R")[k],**same)


def summarize(path):
    seq=all_checks(path)
    before=effective(path,False)
    complete=effective(path)
    change=[measure(a,b) for a,b in zip(complete,complete[1:])]
    peak=[max_component(seq,nm,i) for i,nm in enumerate(("roll","pitch","yaw"))]
    fmax=max(seq,key=lambda p:p["peak_Nm"])
    stage_boundaries=[("E0",before[0]),("E1_ground",before[-1])]
    if path["L"]:
        stage_boundaries.append(("lift_end",complete[-1]))
    return dict(side=path["side"],path_id=path["id"],B_pass=path["B_pass"],C_pass=path.get("C33_pass",False),
                B_last_node=max(f["node"] for f in path["B"] if f["accepted"]),
                C_last_node=max((f["node"] for f in path["C"] if f["accepted"]),default=None),
                exact_C_intermediate=path.get("extra32_pass",0),lift_pass=path.get("lift_pass",False),
                lift_extra_checked=path.get("lift_extra_coverage",0),lift_extra_pass=path.get("lift_extra_pass",0),
                max_lift_mm=path.get("lift_last_mm",0.),selected_lift_rule=path.get("lift_path"),
                peak=peak, motor_peak_row=frame_row(fmax),
                min_margins={k:min(row["margins"][k] for row in seq if row["margins"][k] is not None)
                    for k in seq[0]["margins"]},
                max_force_error_N=max(r["force_error_N"] for r in seq),
                max_moment_error_Nm=max(r["moment_error_Nm"] for r in seq),
                max_virtual_work_error_Nm=max(r["virtual_work"]["combined_peak_error_Nm"] for r in seq),
                max_node_wheel_clearance_error_mm=max(max(0.,-.05+np.min(r["state"]["W_A_floor_mm"])*-1.) for r in seq),
                max_cell_adjacent_N=max(d["cell_change_N"] for d in change),
                max_foot_force_adjacent_N=max(np.max(abs(d["foot_reaction_delta_N"])) for d in change),
                max_motor_angle_adjacent_deg=max(np.max(abs(d["motor_delta_deg"])) for d in change),
                max_motor_torque_adjacent_Nm=max(np.max(abs(d["motor_delta_Nm"])) for d in change),
                largest_load_increase_of_unloading_foot_N=max(0.,max(
                    d["foot_reaction_delta_N"][1-support(path["side"]),2] for d in change)),
                stage_boundaries={name:frame_row(f) for name,f in stage_boundaries})


def plot(result):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9})
    fig,axs=plt.subplots(2,2,figsize=(12,7),layout="constrained",sharex=True)
    for side,path in result.items():
        z=effective(path)
        order=[p["s"]+(1. if p["stage"]=="lift" else 0.) for p in z]
        k=support(side); u=1-k
        forces=np.array([p["foot_load_N"] for p in z])
        axes=np.array([p["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"] for p in z])
        gait=[p["peak_Nm"] for p in z]
        c1="#1D70A2" if side=="R" else "#BE5C28"
        axs[0,0].plot(order,forces[:,k,2],label=f"{side} support",color=c1,marker=".",ms=2)
        axs[0,0].plot(order,forces[:,u,2],label=f"{side} unloading",color=c1,ls=":")
        axs[0,1].plot(order,axes[:,k,1],color=c1,label=f"{side} support",marker=".",ms=2)
        axs[0,1].plot(order,axes[:,u,1],color=c1,label=f"{side} unloading",ls=":")
        axs[1,0].plot(order,gait,label=f"{side} support path",color=c1,marker=".",ms=2)
        axs[1,1].plot(order,[1e3*p["lift_m"] for p in z],color=c1,label=f"{side} unloading",marker=".",ms=2)
    axs[0,1].axhline(-16.,color="#555555",lw=.8,ls="--")
    axs[1,0].axhline(11.16,color="#555555",lw=.8,ls="--")
    for axis,title,label in zip(axs.ravel(),("Contact load","Signed local ankle pitch","Peak motor torque","Unloaded sole clearance"),("N","N m","N m","mm")):
        axis.axvline(1.,color="#888888",lw=.8,ls="--")
        axis.set(title=title,ylabel=label)
        axis.grid(alpha=.22)
        axis.legend(fontsize=7,loc="best",ncol=2)
    for axis in axs[1]:
        axis.set_xlabel("Path progress (dimensionless)")
    fig.suptitle("Paraxis | O7P7 | shared E0 to grounded zero load and 5 mm lift",fontsize=14)
    fig.savefig(HERE/"双侧卸载与足踝需求曲线.png",dpi=175)
    plt.close(fig)


def link(name,label):
    return f"[{label}](<{(HERE/name).as_posix()}>)"


def report(result,summaries,diagnostics,paired,used,counts):
    total=OLD+used
    out=[
        "# Paraxis O7P7 双侧单足连续卸载及足踝沿途需求专项结项报告",
        "",
        "**v1.0 · 2026-12-01 · 提交三方联合审核**",
        "",
        "从同一 800 mm 双足水平站姿分别转移到左、右单足承载。两条路径均达到触地零载，"
        "并在各自实际零载姿态上重选离地短段。以下是固定 O7P7、15 kg、250 mm 中立站距及理想 14 mm 偏置 Roll-first 足踝的准静态采样证据。",
        "",
        "## 一、共同起点与归档回归",
        "",
        "归档 E0 配载按前序 100 kPa 回放，腿轴峰值 5.606594 N·m，两踝 Pitch 均约 −2.172208 N·m。"
        "本轮重新配载后两脚各 73.575 N，压力不超过 80 kPa，起点姿态和载荷阵列在两条路径中共用。"
        "双侧归档触地、离地两事件均复现，最大 Pitch 分别为 15.395327 和 15.040999 N·m。"
        "归档约 0.150 N·m 腿矩裕量的 16.290 N·m 试案单独保留。",
        "",
        link("A_共同起点与历史四端点回归.json","原姿态、原配载和本轮共同起点")+" · "+link("执行登记与输入指纹.json","签批、输入和首轮计划"),
        "",
        "## 二、双侧路径与剩余裕量",
        "",
        "| 承载侧 | 17 节点 | 33 节点 | 其余区间中点 | 离地短段 | 全程最大 Pitch | 全程最大 Roll | 全程最大 Yaw |",
        "|---|---|---|---|---|---:|---:|---:|",
    ]
    for side,z in summaries.items():
        val={a["component"]:a["abs_peak_Nm"] for a in z["peak"]}
        out.append(f"| {side} | {'通过' if z['B_pass'] else '停止'}至 {z['B_last_node']} | "
                   f"{'通过' if z['C_pass'] else '未通过'}至 {z['C_last_node']} | {z['exact_C_intermediate']}／32 | "
                   f"{z['max_lift_mm']:.3f} mm，额外内点 {z['lift_extra_pass']}／{z['lift_extra_checked']} | "
                   f"{val['pitch']:.6f} | {val['roll']:.6f} | {val['yaw']:.6f} |")
    out += ["","力矩单位为 N·m。Pitch 的 16 N·m 限幅余量如下。CoP、压力、摩擦和力矩均取各自的最小同帧裕量。",
            "",
            "| 承载侧 | Pitch 余量（N·m） | 腿轴峰值／余量（N·m） | 主动角／θ 最小裕量（°） | CoP 最小留边超额（mm） | 压力／摩擦余量 | 相邻最大足载／单格变化（N） |",
            "|---|---:|---:|---:|---:|---:|---:|"]
    for side,z in summaries.items():
        m=z["min_margins"]
        out.append(f"| {side} | {m['pitch_Nm']:.6f} | {z['motor_peak_row']['drive_peak_Nm']:.6f}／{m['continuous_motor_Nm']:.8f} | "
                   f"{m['active49_deg']:.8f}／{m['theta_deg']:.6f} | {m['CoP_mm']:.6f} | "
                   f"{max(m['pressure_kPa'],0.):.6f} kPa／{m['friction']:.6f} | {z['max_foot_force_adjacent_N']:.6f}／{z['max_cell_adjacent_N']:.6f} |")
    out += [
        "",
        "两条路径的足印和足底姿态在零载末帧之前固定。R1 对机身姿态采用三次平滑进度，L2 采用线性进度。"
        "通过原闭环分支求解腿部几何，主角按同一欧拉坐标图展开，并逐段检查净空、奇异性及角度变化。"
        "原 17 点的姿态和配载在 33 点的偶数索引处逐项保留，奇数索引以独立内点法重建。"
        "两个载荷锚点之间按固定编号插值三维格点力，再对竖向压力施加两脚各自零和的修正，使重力合矩随质心变化闭合。"
        "修正在两端归零，支撑面位置固定。对 33 点的每个区间再检查一个内点，记录力、矩、压力和不等式残差。"
        "轮组在所有正式采样中均离地。",
        "",
        "离地时两条路径分别继承各自第 32 节点的原配载，卸载脚平放沿世界 +Z 抬升，机身跟随每步局部求得的姿态。"
        "机身和脚掌按分段线性规则延拓，使用同一压力修正检查短段内点。s 是进度参数，相邻变化量按本次采样报告。"
        "通过结论覆盖已检查节点及区间内点。实际踝行程、机械限位、动态冲击、速度和热能力仍待验证。",
        "",
        link("双侧逐帧足踝与载荷.csv","有符号逐帧数据")+" · "+link("并列峰值与边界详情.csv","同帧关节、角度和全部载荷峰值")+" · "+
        link("逐段增量及轴展开.csv","相邻节点差值")+" · "+link("双侧卸载与足踝需求曲线.png","双侧路径曲线"),
        "",
        "## 三、沿途足踝需求及配对",
        "",
    ]
    for side,z in summaries.items():
        mask=[]
        for p in z["peak"]:
            k=("L","R").index(p["ankle"])
            a=p["ankle_angles_deg"][k]
            N=p["ground_force_world_N"][k][2]
            mask.append(f"{p['component']} {p['signed_peak_Nm']:+.6f} N·m（{p['stage']} {p['node']}，{p['ankle']} 踝，"
                        f"Roll／Pitch {a[0]:.3f}°／{a[1]:.3f}°，法向 {N:.3f} N）")
        out+=["- "+side+" 承载路径峰值为"+"、".join(mask)+"。"]
    audit=read("镜像轴序独立复核及最近角配对.json")
    nearest=audit["nearest_pair_at_minimum_normal_difference"]
    a0,b0=nearest["A"],nearest["B"]
    droll,dpitch=nearest["angle_absdiff_Roll_Pitch_deg"]
    max_angles=np.max([a["max_abs_deg"] for a in audit["angles_by_path"].values()],axis=(0,1))
    out += ["", f"两条路径检查到的局部轴角绝对值上界为 Roll **{max_angles[0]:.3f}°**，"
                 f"Pitch **{max_angles[1]:.3f}°**。Yaw 保持锁定。"
                 f"独立镜像复算 {sum(a['passed'] for a in audit['mirrors'])}／{len(audit['mirrors'])} 个同帧姿态，核对了两脚轴符号、八轴置换和地面力。"]
    near=[p for p in paired if p["type"]=="both_near"]
    exact=[p for p in paired if p["type"]=="equal_within_numeric_resolution"]
    checks=diagnostics["pairs"]
    share=sum(p["both_axes_common"] for p in checks)
    lead=max(near,key=lambda q:abs(q["normal_diff_N"]),default=None)
    out+=["",f"镜像统一到左踝局部轴的正方向后，以双轴各 ≤0.5° 且法向载荷差 ≥10 N 作近邻配对，以 10⁻⁶° 作为数值重合阈值。"
         f"取得 **{len(exact)}** 组数值重合、**{len(near)}** 组双轴近邻，"
         f"另有 **{sum(p['type']=='roll_only' for p in paired)}** 组仅 Roll 邻近和 "
         f"**{sum(p['type']=='pitch_only' for p in paired)}** 组仅 Pitch 邻近。"]
    if not exact and not near:
        out += [f"在既定载荷差下没有双轴角度重叠。最近一对是 {a0['path_id']}／{a0['stage']}／{a0['node']} "
                f"与 {b0['path_id']}／{b0['stage']}／{b0['node']} 的 {a0['leg']} 踝。"
                f"两者法向力 {a0['normal_N']:.3f}／{b0['normal_N']:.3f} N，Roll／Pitch 角差 "
                f"{droll:.3f}°／{dpitch:.3f}°，有符号 Pitch 差 {nearest['signed_moment_delta_Nm'][1]:+.3f} N·m。"
                "这里只记录单轴接近的诊断证据。"]
    if lead:
        a,b=lead["A"],lead["B"]
        dr,dp=lead["angle_absdiff_Roll_Pitch_deg"]
        out += [f"最大双轴近邻载荷差发生于 {a['path_id']}／{a['stage']}／{a['node']} 的 {a['leg']} 踝与 "
                f"{b['path_id']}／{b['stage']}／{b['node']} 的 {b['leg']} 踝。"
                f"法向载荷为 {a['normal_N']:.3f}／{b['normal_N']:.3f} N，"
                f"Roll／Pitch 角差为 {dr:.3f}°／{dp:.3f}°，同一次见证的有符号 Pitch 差为 "
                f"{lead['signed_axis_moment_diff_Nm'][1]:+.3f} N·m。"]
    if checks:
        out += [f"{len(checks)} 对代表样本按同一候选姿态、各自原地面合力重新投影 Roll／Pitch 联合力矩集，**{share} 对**有共同解。"
                "近邻角差仍需计入实际机械参考函数。单次配载扳手及两个邻近角可行集用于反求弹性机构需求，机械规律需另行验证。"]
    out += ["",link("同角不同载荷全样本.json","同角不同载荷配对及接触模式")+" · "+
            link("约束诊断及同角联合力矩可行集.json","约束归因和同角对照")+" · "+
            link("镜像轴序独立复核及最近角配对.json","镜像校验及双轴最邻近样本"),"",
            "## 四、失败试案与研究停点",""]
    for q in diagnostics["blocked"]:
        out.append(f"- {q['path']} 第 {q['node']} 节点双单纯形返回 {q['original']['issue']}。保留原失败姿态，"
                   +("同约束内点法在同姿态找到配载，属于单次求解器阻断。" if q["same_model_other_basis"]["accepted"]
                     else "同姿态复算仍失败，详细约束诊断见原始数据。"))
    direct=diagnostics["direct_lift"]
    if direct:
        lo,hi=min(d["residual"]["leg_excess_Nm"] for d in direct),max(d["residual"]["leg_excess_Nm"] for d in direct)
        out.append(f"- 六个直接抬升试案均在 0.625 mm 处失败。该姿态下单足合力矩给出的腿轴超额为 "
                   f"{lo:.6f}～{hi:.6f} N·m。保留失效路径和后续局部重选数据。")
    for side,z in summaries.items():
        p=result[side]
        if (HERE/(p["id"]+"_局部离地加密试案_follow_target.json")).is_file():
            raw=read(p["id"]+"_局部离地加密试案_follow_target.json")
            bad=[d for d in raw if not d["accepted"]]
            if bad:
                excess=max(-d["margins"]["continuous_motor_Nm"] for d in bad if d.get("margins"))
                out.append(f"- {side} 侧跟踪归档离地姿态的重选支路虽通过主短段节点，"
                           f"{len(bad)} 个区间中点超腿矩上限，最多 {excess:.7f} N·m。正式路径采用前一姿态延拓。")
    out += ["",f"本专项记账 **{used}／1,000** 次，第六轮累计 **{total:,}／24,000** 次。"
            f"分包 A／B／C／诊断分别为 **{counts['A']}／{counts['B']}／{counts['C']}／{counts['diagnostic']}** 次。"
            "回归启动时修正了压力回算和求解器参数传递，均发生在实际求解前，历史输入保留。"
            "专项结项后停止，整机晋级 0 项。",
            "",
            link("求解总账含中断及复跑.jsonl","逐次调用账")+" · "+link("路径验收与约束审计.json","验收快照")+" · "+
            link("路径阶段和复现索引.json","路径、采样与文件索引")+" · "+link("复现说明.md","运行顺序与依赖")+" · "+
            link("结项文件_SHA256.json","成果指纹")]
    (HERE/REPORT).write_text("\n".join(out)+"\n",encoding="utf-8")


def main():
    registration=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(p))==v for p,v in registration["sources"].items())
    assert all(n.digest(PRIOR/k)==v for k,v in read(PRIOR/"结项文件_SHA256.json").items())
    a=read("A_共同起点与历史四端点回归.json")
    diagnostics=read("约束诊断及同角联合力矩可行集.json")
    paired=read("同角不同载荷全样本.json")
    result=final_paths()
    assert set(result)==set(SIDES) and all(q["accepted"] for q in a["endpoints"].values())
    finals, intervals, peaks, index, summaries=[],[],[],{},{}
    for side,path in result.items():
        checks=all_checks(path)
        for row in checks:
            numeric_check(row,a["E0"],path)
        chron=effective(path)
        for k in range(17):
            if len(path["C"])>2*k and path["C"][2*k]["accepted"]:
                item,b=path["C"][2*k],path["B"][k]
                assert item["old_main_node"]==k and np.max(abs(np.array(item["pose"])-b["pose"]))<1.e-11
                assert item["pressure_grid_N"]==b["pressure_grid_N"]
        if path["L"]:
            assert path["L"][0]["pressure_grid_N"]==path["C"][-1]["pressure_grid_N"]
            assert path["L"][0]["pose"]==path["C"][-1]["pose"]
        summaries[side]=summarize(path)
        summary=summaries[side]
        finals.extend(map(frame_row,checks))
        intervals.extend(dict(path=path["id"],support=side,stage_A=x["stage"],stage_B=y["stage"],
                    node_A=x["node"],node_B=y["node"],**measure(x,y)) for x,y in zip(chron,chron[1:]))
        peaks.extend(summary["peak"])
        peaks.append(dict(component="motor",abs_peak_Nm=summary["motor_peak_row"]["drive_peak_Nm"],
                          **summary["motor_peak_row"]))
        stage=list(p.name for p in sorted(HERE.glob(path["id"]+"_*.json")))
        index[side]=dict(B_plan=path["plan"],files=stage,lift_rule=path.get("lift_path"),
            fixed_grid=dict(cells_each=CELLS,order="x-major then y; index L 0..719 then R 720..1439",
                           grid_local_m=D.mask_grid("original")[0]),
            main_to_dense_index={i:2*i for i in range(17) if len(path["C"])>2*i},
            event_start="common A E0 allocation",lift_start="same path C33 node32 with original allocation")
        peak=(max(row["peak_Nm"] for row in checks),summary["min_margins"]["active49_deg"])
        print(side,path["id"],summary["selected_lift_rule"],len(checks),
              [r["abs_peak_Nm"] for r in summary["peak"]],peak,flush=True)
    csv_file("双侧逐帧足踝与载荷.csv",finals)
    csv_file("逐段增量及轴展开.csv",intervals)
    csv_file("并列峰值与边界详情.csv",peaks)
    dump("路径阶段和复现索引.json",index)
    plot(result)
    calls=ledger()
    returns={}
    for p in HERE.glob("返回_*.jsonl"):
        for r in rows(p.name):
            returns[(p.name.replace("返回_","调用_",1),r["call"])]=r["status"]
    fail_front=sum(r=="exception" for r in returns.values())
    for row in calls:
        stream("求解总账含中断及复跑.jsonl",dict(row,status=returns.get((row["log"],row["call"]),"started_without_return")))
    counts=Counter(r["package"] for r in calls)
    used=len(calls)
    assert used<=1000 and all(counts[k]<=v for k,v in LIMIT.items())
    assert len(returns)==used
    dump("路径验收与约束审计.json",dict(input_fingerprint=registration["sources"],summary=summaries,
         budgets=LIMIT,counts=dict(counts),used=used,cumulative=OLD+used,scope="quasi-static ideal-ankle path discretization",
         promoted=0,exceptions=fail_front))
    (HERE/"复现说明.md").write_text(
        "# 复现说明\n\n"
        "将本专项 Python 源文件置于同层的独立空输出目录，保持与历史归档的相对层级。"
        "按顺序运行下列命令。初始登记会验证签批 SHA-256 和前序清单。"
        "若从已经生成的结果继续，避免重放已有求解。输出使用独占写入和逐次账本。\n\n"
        "```powershell\n$env:PYTHONIOENCODING='utf-8'\npython unload_path.py A\npython unload_path.py B\n"
        "python unload_verify.py\npython unload_lift.py\npython unload_diagnostics.py\npython unload_audit.py\npython unload_report.py\n```\n\n"
        f"Python {platform.python_version()}，NumPy {np.__version__}，SciPy {scipy.__version__}，Matplotlib {matplotlib.__version__}。"
        "确定性初值，连续参数 s，几何消元用解析分支与直接代数，外部 LP／SLSQP 按工作包记账。"
        "原样本 CSV 和 JSON 保留符号、单位及同帧标识。\n",encoding="utf-8")
    report(result,summaries,diagnostics,paired,used,counts)
    dump("结项文件_SHA256.json",{p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"})
    text=(HERE/REPORT).read_text(encoding="utf-8")
    assert all(Path(v).is_file() for v in re.findall(r"\]\(<([^>]+)>\)",text))
    print("used", used,dict(counts),"exceptions",fail_front,flush=True)


if __name__=="__main__":
    main()

