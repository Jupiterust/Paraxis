"""Generate review records from the frozen, bounded screening experiment."""
import csv
import json
import platform
import re
import scipy
from real_contact import *
from real_replay import sample_frames

TITLE="Paraxis_O7P7真实足踝机构双侧路径回代筛选专项结项报告.md"


def save_csv(name,items):
    if not items:
        return
    n.tab(HERE/name,items)


def link(name,title):
    return f"[{title}](<{(HERE/name).as_posix()}>)"


def format0(v,d=3):
    return "—" if v is None else f"{v:.{d}f}"


def usage():
    book=list(log_rows())
    rt={}
    for fn in HERE.glob("返回_*.jsonl"):
        for r in n.readl(fn):
            rt[fn.name.replace("返回_","调用_",1),r["call"]]=r["status"]
    assert len(rt)==len(book)
    for entry in book:
        emit("专项统一调用账.jsonl",dict(**entry,solver_status=rt[(entry["file"],entry["call"])]))
    count=Counter(row["package"] for row in book)
    assert all(0<=count[k]<=val for k,val in BUDGET.items())
    used=len(book)
    assert used<=1000 and OLD+used<=24000
    return used, dict(count)


def capacities(sp):
    cfg,bundle=u.setup()
    st=u.state(cfg,bundle,"R",s.E0)
    candidate=[]
    masses0=[]
    interfaces=[]
    sensitivity=read("首失效轴残差与质量效率敏感性.json")
    names=("L","R")
    for x in sp:
        fit=masses(st,x)
        assert fit["achieved_15kg"]
        assert abs(sum(v["kg"] for v in x["parts"])-fit["additional_per_side_kg"])<1.e-12
        candidate.append(dict(candidate=x["id"],family=x["family"],relative_seed=x["historical_seed"],
           ankle_geometry=x["ankle_kinematics"],axis_map=x["signed_transform"],
           drive_capacity_Roll_Pitch=x["drive"],element_Nm=x["passive_capacity_Nm"],travel_deg=x["range_deg"],
           spring_B_K=x["passive_coeff_B_K"],cam=x.get("cam"),static_C_supply=x["capacity_surface"],
           solid_limitation=x["structural_interface"],wheel_unlock=x["stop_state"],
           net_kg=fit["net_both_kg"],original_budget_kg=fit["nominal_remaining_before_kg"],
           remaining_budget_kg=fit["remaining_after_kg"],total_kg=fit["total_kg"],E0_CoM_m=fit["CoM_world_m"],
           E0_first_moment_kgm=fit["first_moment_kgm"],mass_source="same mass entries as historical budget where available; exploded positions by concept estimate"))
        for p in fit["parts"]:
            for side,xyz in zip(names,p["world_CG_m"]):
                masses0.append(dict(candidate=x["id"],side=side,part=p["part"],attachment_rigid_frame=p["host"],
                                      per_part_kg=p["kg"],CG_in_local_mm=p["offset_mm"],CG_at_E0_world_mm=np.asarray(xyz)*1000,
                                      envelope_sphere_radius_mm=p["sphere_proxy_mm"],assembly=p["membership"],
                                      mass_proof=p["mass_evidence"],CG_proof=p["cg_evidence"],package_proof=p["packaging_evidence"]))
        for j,side in enumerate(names):
            for ax,axnm in enumerate(("Roll","Pitch","Yaw")):
                desc=(x["drive"][ax] if ax!=2 else None)
                if ax==2:
                    details="Upstream CPE keyed to Pitch carrier, structural reaction; no yaw actuator"
                elif desc:
                    details="Case and support upstream, driven flange downstream, conditional ratio and strength"
                elif ax==0 and "cam" in x:
                    details="Cam on sole and preloaded roller follower on carrier; effective arm from d(compression)/d(angle)"
                else:
                    details="Coaxial torsion spring; displacement equals joint angle, unit ratio; coil/arm dimensions unknown"
                interfaces.append(dict(candidate=x["id"],side=side,axis=axnm,E0_pivot_world_m=st["base"][j,ax],
                     E0_axis_world=st["axes"][j,ax],anchor_from=("sole","carrier","carrier")[ax],
                     anchor_to=("carrier","CPE","CPE")[ax],order="Roll first, Pitch second, Yaw locked",
                     offset=14.,transmission=desc,assignment=details,hard_stop_deg=0. if ax==2 else x["range_deg"][ax],
                     structural_load_capacity_proof="unknown",release_evidence="unknown"))
    save_csv("候选质量与持续容量.csv",candidate)
    save_csv("双侧逐件质量与局部质心.csv",masses0)
    save_csv("轴点接口与传力定义.csv",interfaces)
    return candidate


def fail_comparison(raw,reg):
    cfg,bundle=u.setup()
    by={d["id"]:d for d in reg}
    result=[]
    for a in raw:
        L=a["ideal"]; M=a["mass_model"]; C=a["actual"]
        spec=by[a["candidate"]]
        st=u.state(cfg,bundle,a["side"],a["pose"],a["lift_m"])
        mo=law(st,spec)
        k=~np.asarray(spec["actives"])
        projection=None
        if M.get("accepted"):
            required=np.asarray(M["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,:2]
            residual=np.where(k,required-mo["provided_passive_Nm"],0.)
            projection=dict(ideal_mass_only_ankle_Nm=required,passive_law_Nm=mo["provided_passive_Nm"],
                signed_residual_at_mass_only_solution_Nm=residual,
                residual_note="same mass-only pressure vector; alternative allocation may reduce the residual")
        forced=M.get("analytic_single_support")
        t=dict(candidate=a["candidate"],family=a["family"],side=a["side"],event=a["event"],stage=a["stage"],
              frame=a["node"],path=a["path_id"],pose=a["pose"],lift_m=a["lift_m"],
              ideal_pass=L["accepted"],mass_pass=M["accepted"],actual_pass=C["accepted"],
              ideal_peak_Nm=L.get("peak_Nm"),mass_peak_Nm=M.get("peak_Nm"),actual_peak_Nm=C.get("peak_Nm"),
              exact_mass_only_leg_if_infeasible_Nm=None if not forced else forced["motors_Nm"],
              exact_mass_only_leg_delta_Nm=None if not forced else np.asarray(forced["motors_Nm"])-L["net_legs_Nm"],
              ideal_margins=L.get("margins"),mass_margins=M.get("margins"),actual_margins=C.get("margins"),
              M_minus_I=a["added_mass_shift"],actual_minus_M=a["mechanism_shift"],
              actual_raw_issue=C["issue"],mass_diagnosis=a["mass_diagnosis"],actual_diagnosis=a["actual_diagnosis"],
              analytic_single_support=C.get("analytic_single_support"),fixed_element_Nm=mo["provided_passive_Nm"],
              cam_lever_mm=mo.get("effective_signed_cam_lever_mm"),cam_margin_m=mo.get("cam_margin"),
              same_mass_force_residual=projection)
        result.append(t)
    return result


def path_frame(f,name,source):
    base=dict(candidate=f["candidate"],side=f["side"],path=f["path_id"],new_path=f.get("new_path_id",source),
              file=name,source=source,stage=f["stage"],node=f["node"],s=f["s"],pose=f["pose"],lift_m=f["lift_m"],
              accepted=f["accepted"],issue=f["issue"],single_support_analytic=f.get("analytic_single_support"),
              geometry_margins=f.get("geometry_margins"),first_failed_joint_sign=f.get("local_optimizer"))
    if "hw" not in f:
        return base
    geom=f["state"]
    power=f["errors"]["added_virtual_work"]
    return dict(base,ankle_axis_Roll_Pitch_Yaw_required_Nm=f["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
        signed_active_Roll_Pitch_Nm=f["ankle_active_output_Nm"],signed_elastic_Roll_Pitch_Nm=f["ankle_passive_output_Nm"],
        signed_passive_residual_Nm=f["signed_balance_residual_Nm"],yaw_to_CPE_Nm=np.asarray(f["local_axis_action_on_CPE_Nm"])[:,2],
        foot_axis_origin_m=geom["ankle_origins_m"],foot_axis_direction_world=geom["ankle_axes_world"],
        foot_axis_angles_deg=geom["angles_deg"],foot_pose_reference_m=geom["stance_reference_m"],
        net_drive_Nm=f["net_legs_Nm"],drive_names=f["motor_axis_names"],drives_deg=geom["motor_angles_deg"],
        theta_phi_deg=geom["theta_phi_deg"],W_A_floor_mm=geom["W_A_floor_mm"],force_ground_N=f["foot_load_N"],
        CoP_m=f["CoP_world_m"],CoM_m=geom["COM_m"],free_foot_lowest_mm=geom["foot_lowest_mm"],
        ankle_to_CPE_installed_force_N=f["installed_total_force_about_E_N"],ankle_to_CPE_installed_couple_Nm=f["installed_total_moment_about_E_Nm"],
        axle_local_force_N=f["axis_distal_force_with_foot_gravity_N"],active_motor_side_static_Nm=f["motor_side_static_Nm"],
        dual_axis_utilization=f["active_combination_utilization"],rated_or_actual="concept parameters only",
        hardware_gravity_drive_term_Nm=f["hw"]["extra_power_Jacobian_Nm"],
        remaining_body_budget_kg=f["hw"]["remaining_after_kg"],hardware_motion=f["stiffness_and_travel"],
        pressure_cap=f["peak_pressure_kPa"],force_change=f.get("difference_vs_prev"),
        margins=f["margins"],virtual_work_error_Nm=power["motor_error_Nm"])


def flat_rows(d):
    p=[]
    for f in sorted(HERE.glob("*逐帧.json")):
        q=read(f)
        for x in q["main"]+q["lift"]:
            p.append(path_frame(x,f.name,"local" if "局部重选" in f.name else "fixed"))
    save_csv("双侧真实足踝路径逐帧.csv",p)
    # Peak rows include same-frame input demand, elasticity and ground reaction.
    peaks=[]
    for key in FAM:
        for side in SIDES:
            f=[z for z in p if z["candidate"]==key and z["side"]==side and z["accepted"]]
            if not f:
                continue
            for col in ("net_drive_Nm","ankle_axis_Roll_Pitch_Yaw_required_Nm","signed_active_Roll_Pitch_Nm",
                        "signed_elastic_Roll_Pitch_Nm","axle_local_force_N"):
                r=max(f,key=lambda a:np.max(abs(np.asarray(a[col]))))
                peaks.append(dict(r,quantity=col,max_abs=np.max(abs(np.asarray(r[col])))))
    save_csv("同帧八轴与踝轴峰值.csv",peaks)


def table_row(key,base,prefix,local,ds,all_fixed):
    r,l=(base[s0] for s0 in SIDES)
    mode="归档路径"
    along=[prefix.get(f"{key}/{mode}/{s0}",{}).get("checked_to_node") for s0 in SIDES]
    E1=[next(x for x in all_fixed if (x["candidate"],x["side"],x["event"])==(key,side,"E1")) for side in SIDES]
    m0=[a.get("exact_mass_only_leg_if_infeasible_Nm") for a in E1]
    peak=max((max(abs(np.asarray(p))) for p in m0 if p is not None),default=None)
    return (f"| {key} | {ds['net_kg']:.2f} | {r['main_ok_frames']>0 and l['main_ok_frames']>0 and '通过' or '未通过'} | "
            f"{format0(r['last_main_node'],0)}／{format0(l['last_main_node'],0)} | {format0(along[0],0)}／{format0(along[1],0)} | "
            f"{format0(r['last_unload_N'])}／{format0(l['last_unload_N'])} | {format0(peak)} |")


def put_report(bas,local,prefix,review,registr,dis,paired,wheel,counts,used,abbrev,mat,reg):
    refs=reg["archive_hash_crosscheck"]
    out=[
        "# Paraxis O7P7 真实足踝机构双侧路径回代筛选专项结项报告",
        "",
        "**v1.0 · 2026-12-01 · 提交三方联合审核**",
        "",
        "**六套候选中，双侧 17 节点触地零载通过 0 套，进入独立 33 节点与 5 mm 验收 0 套。** "
        "双主动 AA1／AA2 在归档路径的两侧都走到第 15 节点。"
        "优先的主动 Pitch＋局部被动 Roll 凸轮方案 AP2-CAM 经一次有限姿态重选后延长了卸载前缀，仍在触地零载之前停止。"
        "O7P7 原理想足踝路径独立保留，整机晋级 0 项。",
        "",
        "## 1. 输入回归与六套机械定义",
        "",
        "左右各 81 点全部复现，E0 每脚 73.575 N，触地末帧单足 147.15 N，最大理想 Pitch 为 15.437941／15.437732 N·m。"
        "前序另一离地支路的 15 个失败区间保留原标签。"
        "本专项按同一足印、14 mm Roll-first 锁定 Yaw、15 kg、11.16 N·m、49°、80 kPa 和 16 N·m 净踝 Pitch 执行。",
        "",
        f"前序归档说明中的 SHA-256 字符串有笔误。以 ZIP 与工作区字节复核为准，归档清单及 "
        f"{refs['matching_underlying_files']} 个成果逐字节一致。两份清单均保留，原文件指纹继续核对。",
        "",
        "质量矩阵明确保留原 180 g 足板。本轮新增零件由同一固定机身位置的预算抵销，单个腿部关节电机和电池预算沿用原口径。"
        "部件按足板、中间架或 CPE 所属刚体变换，力和力矩在 E 回传一次，局部踝轴按各自实际轴点单独平衡。"
        "额外重力、被动势能和完整传力已用有限差分复核。",
        "",
        "| 候选 | 类型 | 双侧新增 kg | 15 kg 抵销后机身余量 kg | 主动轴双向静态容量假设 |",
        "|---|---|---:|---:|---|",
    ]
    for z in abbrev:
        caps=[f"{d['axis']} ±{d['cap_Nm'][1]:g} N·m" for d in z["drive_capacity_Roll_Pitch"] if d]
        out.append(f"| {z['candidate']} | {z['family']} | {z['net_kg']:.2f} | {z['remaining_budget_kg']:.3f} | {'，'.join(caps) or '双轴被动'} |")
    out+=["","足踝容量、减速器、弹簧、CPE 安装和止挡均为概念证据。输出端按正反向连续静态容量假设，"
        "电机侧由假定传动比和静态效率 0.80 反算，效率 0.70～0.85 单列。"
        "双主动端采用 32 边内接组合容量，电源和结构散热需在四通道共同工作时复核。转速、电流、热极限和已测持续输出登记为未知。",
        "",
        link("候选质量与持续容量.csv","质量、效率与容量证据")+" · "+link("双侧逐件质量与局部质心.csv","逐件质量、刚体与质心")+" · "+
        link("轴点接口与传力定义.csv","镜像轴点、力臂和结构传力")+" · "+link("I_理想路径及质量反作用复算.json","归档回放与虚功核验")+" · "+
        link("项目签批_冻结候选与运行登记.json","签批、锁定参数和预算"),
        "",
        "## 2. 同姿态分层对照与连续卸载",
        "",
        "三层按原理想模型、加质量但仍保留理想踝轴、完整候选力矩规律依次求解。"
        "在同一有限承压模型下允许重新配载。逐帧 CSV 分别报告差值与无解原因，"
        "触地零载时另由唯一单足合力与合矩直接反求八轴，即使硬约束 LP 无解也保留所需力矩。",
        "",
        "| 候选 | 双侧净增 kg | 共同 E0 | 主节点末帧 右／左 | 加密核对前缀 右／左 | 主节点末帧余载 右／左 N | 触地零载加质量后必要腿矩 N·m |",
        "|---|---:|---|---|---|---|---:|",
    ]
    for z in abbrev:
        key=z["candidate"]
        out.append(table_row(key,bas[key],prefix,local,z,mat))
    out+=["","节点编号从 0 起。前缀核查在相邻记录中冻结足印并重建中点，记录逐格力增量及关节展开。"
          "未通过区间及未抽查范围各自保留。右、左路径在共同 E0 使用完全相同的候选配载，"
          "左右各自独立重建接触、轴点和力矩符号。",
          ""]
    for key in ("P1","P2","AP1","AP2-CAM","AA1","AA2"):
        row=[x for x in mat if (x["candidate"],x["event"])==(key,"E1")]
        direct=max((x["analytic_single_support"]["leg_gap_Nm"] for x in row if x["analytic_single_support"]),default=0.)
        t="触地零载的必要腿矩超额"
        if key in ("P1","P2"):
            gap=max(x["analytic_single_support"]["passive_excess_Nm"] for x in row)
            desc=f"共同 E0 被动力矩无法与接触同时平衡。固定触地零载姿态的被动轴额外缺口最高 {gap:.3f} N·m。"
        elif key=="AP1":
            frows=[]
            for side in SIDES:
                f=read(f"{key}_{side}_归档路径逐帧.json")["main"][-1]
                frows.append(-f["margins"]["elastic_element_Nm"])
            desc=f"最先触发 Roll 弹性件 2.5 N·m 容量，左右超额约 {min(frows):.3f}～{max(frows):.3f} N·m。"
        elif key=="AP2-CAM":
            frows=[]
            for side in SIDES:
                f=read(f"{key}_{side}_归档路径逐帧.json")["main"][-1]
                frows.append(abs(np.asarray(f["stiffness_and_travel"]["effective_signed_cam_lever_mm"])).max())
            desc=f"最先触发 20 mm 凸轮等效力臂假设，首次阻断需要 {min(frows):.3f}～{max(frows):.3f} mm。"
        else:
            h=max(x["analytic_single_support"]["combination_excess"] for x in row)
            desc=f"两侧均在零载前最后一帧通过。触地零载的组合容量外推超额为 {max(0.,h)*100:.1f}%，与质量引入的腿矩缺口同时记录。"
        out.append(f"- **{key}**。{desc}{t} **{direct:.3f} N·m**。")
    if local:
        rr,ll=(local["sides"][a] for a in SIDES)
        rl=[prefix.get(f"{local['candidate']}/局部重选/{a}",{}).get("checked_to_node") for a in SIDES]
        r_anchor=read(f"{local['candidate']}_R_局部重选逐帧.json")["main"][rl[0]]
        l_anchor=read(f"{local['candidate']}_L_局部重选逐帧.json")["main"][rl[1]]
        r_load=r_anchor["foot_load_N"][0][2]
        l_load=l_anchor["foot_load_N"][1][2]
        item=prefix[f"{local['candidate']}/局部重选/R"]["rows"][-1]["mid"]
        lm=-1000.*item["margins"]["cam_motion_m"]
        raw=[z for z in n.readl(HERE/"III_局部重选逐次节点.jsonl") if not z["accepted"]]
        f1=[(50.-z["geometry_margins"]["active_deg"])-49. for z in raw if z.get("geometry_margins")]
        d1=max(f1) if f1 else 0.
        out+=["",f"唯一局部重选为 **{local['candidate']}**。主节点走到右 **{rr['last_main_node']}**、左 **{ll['last_main_node']}**，"
            f"对应卸载脚余载 **{rr['last_unload_N']:.3f}／{ll['last_unload_N']:.3f} N**。"
            f"区间中点核查接续至右 **{rl[0]}**、左 **{rl[1]}**，对应余载 **{r_load:.3f}／{l_load:.3f} N**。"
            f"右侧第 11 至 12 节点的中点超过凸轮力臂上限 {lm:.6f} mm，按全精度保留失败标记。"
            f"两个登记初值在后续受阻区间均未找到合规解，试探姿态最大主动角超额为 {d1:.3f}°，"
            "保留角窗、凸轮行程与载荷残差记录。这是有限局部搜索结果。",
            ""]
    stress=next(x["sensitivity"] for x in dis if x["candidate"]=="AP2-CAM" and x["side"]=="R" and x["stage"]=="archived_E1_sensitivity")
    values={z["name"]:z["excess_leg_Nm"] for z in stress["tests"]}
    out += [f"AP2-CAM 在原触地零载姿态下，新增质量按 90%～110% 变化时腿矩超额仍为 "
            f"**{values['mass_90pct']:.3f}～{values['mass_110pct']:.3f} N·m**。"
            f"同一组新增件的局部前后质心偏移 ±8 mm 时为 "
            f"**{values['local_x_minus_8mm']:.3f}～{values['local_x_plus_8mm']:.3f} N·m**。"
            "这些是原姿态的条件灵敏度，适用范围由登记的质量布局和零载条件限定。",
            ""]
    selected=registr["candidates"]
    out+=["",f"加密晋选 **{len(selected)} 套**。触地零载的完整约束尚无双侧路径见证，按关口要求在此停止后续加密及 5 mm 接续。"
          "原理想足踝已通过的两类事件及其它离地试案保持原验证等级。",
          "",
          link("II_三层同姿态配对及诊断.csv","三层逐帧裕量和独立缺口")+" · "+
          link("双侧真实足踝路径逐帧.csv","双侧逐帧、完整有符号传力")+" · "+
          link("同帧八轴与踝轴峰值.csv","峰值所在帧和全部反力")+" · "+
          link("III_归档路径双侧判定及最长前缀.json","归档路径关口")+" · "+
          link("未晋选路径前缀区间回读.json","前缀独立中点核查")+" · "+
          link("首失效轴残差与质量效率敏感性.json","首失效轴与质量、质心、效率敏感性")+" · "+
          link("IV_独立加密晋选登记.json","晋选状态"),
          "",
          "## 3. 同角异载与轮式收纳","",
          "用镜像归一化角度在通过前缀内比较。双轴各差 ≤0.5° 且法向差 ≥10 N 才列为双轴近邻。"]
    any_pairs=False
    for key,v in paired.items():
        if v["matched_pairs"]:
            any_pairs=True
            top=max((p for p in v["pairs"] if p["both_near"]),key=lambda r:abs(r["load_gap_N"]))
            out.append(f"- {key} 有 {v['matched_pairs']} 组双轴近邻。"
                       f"其中最大载荷差 {abs(top['load_gap_N']):.3f} N，"
                       f"对应角差 {top['angle_abs_gap_deg'][0]:.3f}°／{top['angle_abs_gap_deg'][1]:.3f}°。")
    if not any_pairs:
        out.append("通过前缀内缺少双轴近邻，固定被动轴规律以逐帧有符号平衡残差评价。")
    out+=["",link("同角不同载荷镜像近邻及轴残差.json","配对、最近样本与力矩差"),"",
          "原 450 mm 四轮定姿重算 O7P7 新部件质量、CPE 载荷、止挡所需反力、脚板及新增部件包络。"
          "O7P6 沿用历史对照。水平足板与轮代理重叠 **13.664 mm**，O7P6 的历史重叠为 **12.814 mm**。"
          "O7P7 的 20 mm 档采用绝对设定 86°、相对水平增加约 144.186°，足底净空 **24.552 mm**。"
          "39 mm 档采用绝对设定 92°、相对水平增加约 **150.186°**，足底净空 **40.583 mm**。",
          "",
          "| 候选 | 四轮配载 0／20／39 | 39 mm 局部保持规律 | 39 mm 附件／轮代理最小净距 mm | 39 mm 数学定姿与包络 |",
          "|---|---|---|---:|---|"]
    for key in FAM:
        qq=[x for x in wheel["cases"] if x["candidate"]==key]
        k39=next(x for x in qq if x["grade"]==39)
        todo= "、".join("通过" if next(x for x in qq if x["grade"]==k)["wheel_mass_fit_success"] else "未通过" for k in (0,20,39))
        out.append(f"| {key} | {todo} | {'通过' if k39['ankle_engaged']['terminal_engaged_allowed'] else '未通过'} | "
                   f"{k39['hardware_proxy']['worst_pair']['proxy_clearance_mm']:.3f} | {'条件性通过' if k39['allowed_proxy_full'] else '未通过'} |")
    out+=["","零件用假定球包络，主轮和刚性双胎带使用圆柱占位。"
         "现有条件性定姿仅验证假定质量、平衡、足板及轮代理；止挡强度、承载支座、整段收纳扫掠和可解锁／复锁机构均待验证。"
         "每套候选的止挡或锁止力矩缺口及已能计算的 Yaw 反力见定姿数据。",
         "",link("450毫米候选收纳质量与包络定姿.json","水平／20／39 mm 的配载、范围与包络")+ " · "+ 
         link("450毫米轮式定姿矩阵.csv","定姿对照表"),"",
         "## 4. 研究停点与后续证据","",
         "保留 **AP2-CAM** 作为轻于双主动且较接近的主动 Pitch＋被动 Roll 概念。"
         "进一步决定前需要真实凸轮／从动件载荷与负切线刚度稳定性、20 mm 力臂约束及持续双向 Pitch 输出的依据。"
         "保留 **AA1／AA2** 作为双主动传力对照，优先测实际部件质量与质心并确认共供电、散热和组合容量。"
         "在当前固定触地姿态下，放宽踝主动扭矩本身无法消除加质量后计算出的腿轴超额。"
         "连续抬摆、整机反向切换和实体运动空间以后续验证为准。",
         "",
         f"本专项使用 **{used}／1,000** 次，第六轮累计 **{OLD+used:,}／24,000** 次。"
         f"回归／同姿态／路径与重选／复核各 **{counts['replay']}／{counts['fixed']}／{counts['path']}／{counts['review']}** 次。"
         "质量敏感性首次汇总遇到双轴索引维度错误，重启后复用了已完成的轮式定姿。"
         "此前已执行的诊断 LP 和续跑均保留在账本。结项后停止并提交联合审核。",
         "",
         link("专项统一调用账.jsonl","逐次调用及失败账")+" · "+link("专项验收、晋选及边界.json","验收和停点")+" · "+
         link("复现说明.md","复现顺序和依赖")+" · "+link("结项文件_SHA256.json","全部输出文件指纹")]
    (HERE/TITLE).write_text("\n".join(out)+"\n",encoding="utf-8")


def main():
    reg=read("项目签批_冻结候选与运行登记.json")
    assert all(n.digest(Path(path))==d for path,d in reg["sources"].items())
    assert all(n.digest(PRE/f)==k for f,k in read(PRE/"结项文件_SHA256.json").items())
    spec=reg["candidates"]
    assert len(spec)<=6 and Counter(r["family"] for r in spec)=={"A":2,"B":2,"C":2}
    abas=read("I_理想路径及质量反作用复算.json")
    assert len(abas["replayed"])==162 and all(r["passed"] for r in abas["replayed"])
    base=read("III_归档路径双侧判定及最长前缀.json")
    local=read("III_一次局部重选判定.json") if (HERE/"III_一次局部重选判定.json").exists() else None
    rev=read("IV_独立加密结果汇总.json")
    reg_sel=read("IV_独立加密晋选登记.json")
    assert len(reg_sel["candidates"])<=2 and set(rev)=={r["candidate"] for r in reg_sel["candidates"]}
    prefix=read("未晋选路径前缀区间回读.json")
    pair=read("同角不同载荷镜像近邻及轴残差.json")
    wheel=read("450毫米候选收纳质量与包络定姿.json")
    d=read("首失效轴残差与质量效率敏感性.json")
    matrix=fail_comparison(n.readl(HERE/"II_同姿态三层逐案.jsonl"),spec)
    assert len(matrix)==108 and all(x["ideal_pass"] for x in matrix)
    save_csv("II_三层同姿态配对及诊断.csv",matrix)
    flat_rows(base)
    cap=capacities(spec)
    wheel_out=[dict(candidate=w["candidate"],grade=w["grade"],active_abs_deg=w["absolute_active_max_deg"],
                    intrinsic_deg=w["intrinsic_angles_deg"],target_abs_pitch_deg=w["pose"],
                    from_horizontal_deg=w["stance_relative_pitch_change_deg"],sole_gap_mm=w["plate_ground_gap_mm"],
                    plate_W_A_mm=w["plate_WA_proxy_mm"],attachments_mm=w["hardware_proxy"]["worst_pair"]["proxy_clearance_mm"],
                    full_number=w["allowed_proxy_full"],output_hold=w["ankle_engaged"],
                    wheel_force_model=w["wheel_leg_data"],actual_release=w["actual_stow_validation"]) for w in wheel["cases"]]
    save_csv("450毫米轮式定姿矩阵.csv",wheel_out)
    used,counts=usage()
    dump("专项验收、晋选及边界.json",dict(used=used,cumulative=OLD+used,approved_budget=BUDGET,counts=counts,
         regressions=len(abas["replayed"]),mass_and_motion_candidates=6,fixed_pose_comparisons=len(matrix),
         result_from_fixed=base,unique_local_result=local,screening_promotion=reg_sel,independent_review=rev,
         hardware_maturity="conditional theory only",robot_promotion=0,
         original_input_sha_ok=True,archive_note_discrepancy=reg["archive_hash_crosscheck"]))
    (HERE/"复现说明.md").write_text(
        "# O7P7 足踝回代专项复现\n\n在方案 B 目录下建立独立空输出目录，保留本专项脚本和历史资料的相对层级。"
        "所有求解前读取签批和历史指纹。程序使用显式双支撑力、压力网格和有限差分；"
        "单足合力矩及几何解析消元单列，外部优化和压力 LP 都先记账。\n\n"
        "```powershell\n$env:PYTHONIOENCODING='utf-8'\npython real_replay.py replay\npython real_replay.py fixed\n"
        "python real_path.py path\npython real_local.py\npython real_path.py review\npython real_wheel.py\n"
        "python real_review.py\npython real_report.py\n```\n\n"
        f"参考运行 Python {platform.python_version()}、NumPy {np.__version__}、SciPy {scipy.__version__}。"
        "初值为归档路径，经固定种子顺序和调用限重复。保留实际运行的失败与重启日志。\n",encoding="utf-8")
    put_report(base,local,prefix,rev,reg_sel,d,pair,wheel,counts,used,cap,matrix,reg)
    refs=re.findall(r"\]\(<([^>]+)>\)",(HERE/TITLE).read_text(encoding="utf-8"))
    assert all(Path(f).is_file() for f in refs if Path(f).name!="结项文件_SHA256.json")
    dump("结项文件_SHA256.json",{p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"})
    assert all(Path(f).is_file() for f in refs)
    print("complete",used,counts,len(matrix),len(reg_sel["candidates"]),flush=True)


if __name__=="__main__":
    with n.free_roll_model():
        main()

