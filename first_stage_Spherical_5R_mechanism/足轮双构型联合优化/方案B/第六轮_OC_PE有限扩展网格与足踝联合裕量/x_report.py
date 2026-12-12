"""Build the extended-grid conclusion, audits and numerical evidence tables."""
from x_core import *
from x_screen import branch_edges
from importlib.metadata import version
from collections import defaultdict
import re

TITLE="Paraxis_OC与PE有限扩展网格及足踝联合裕量专项结项报告.md"
ENAMES={"ground":"触地零载","air":"离地 5 mm 零载","remaining":"限幅余载"}


def f(x,p=3):return "—" if x is None else f"{x:.{p}f}"
def link(label,name):return f"[{label}](<{(HERE/name).resolve().as_posix()}>)"
def label(x):return f"OC −{x[1]}%／PE −{x[3]}%（{x}）"
def join(x,p=3):return "／".join(f(v,p) for v in x) if x is not None else "—"


def joint_summary(points,raw,proof):
    cache=defaultdict(list);verified=defaultdict(dict)
    for q in raw:cache[q["id"],q["event"],q["pitch_cap_Nm"],q["side"]].append(q)
    for q in proof:
        if q["independent_accept"]:verified[q["id"],q["event"],q["pitch_cap_Nm"]][q["side"]]=q
    out=[]; detail=[];uncovered=[]
    for ide in configs():
        for event,tier in product(EV,LEVEL_CAPS):
            p=points[ide][event]
            r0=dict(id=ide,event=event,pitch_cap=tier,parent_eligible=(
                  p["formal_both"] if tier in (16,21) else set(verified[ide,event,16 if tier==12 else 12])==set(SIDES)))
            pair=[]
            for side in SIDES:
                a=cache[ide,event,tier,side]
                best=min((q for q in a if q["fit"]["accepted"]),key=lambda row:peak(row["fit"]),default=None)
                if not a:
                    status=("formal_event_unqualified" if not p["formal_both"] else "parent_tier_missing_dual_proof"
                            if tier in (12,8) and not r0["parent_eligible"] else "budget_or_no_attempt")
                    uncovered.append(dict(id=ide,event=event,pitch_cap=tier,support=side,cause=status))
                else:
                    status=[q["fit"]["status"] for q in a]
                x=dict(trials=len(a),status=status,best=best)
                if tier==16 and event=="ground":
                    z=cache[ide,"remaining",16,side]
                    cand=min((q for q in z if q["fit"]["accepted"]),key=lambda r:r["fit"]["unload_normal_N"],default=None)
                    x["remaining_at_cap"]=cand
                    x["remaining_status"]=[q["fit"]["status"] for q in z]
                v=verified[ide,event,tier].get(side)
                if best:
                    q=best["fit"];m0=q["margins"]
                    r1=dict(id=ide,event=event,pitch_cap_Nm=tier,side=side,pose=best["pose"],stage=best["stage"],
                            peak_Nm=q["peak_Nm"],excess_Nm=max(0.,q["peak_Nm"]-CAP),critical=q["critical_axis"],
                            signed_ankle_Roll_Pitch_Yaw_Nm=q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                            upper_reaction_Nm=q["reaction_on_CPE_at_axes_Nm"],
                            upper_reaction_force_at_E_N=q.get("foot_on_CPE_force_at_E_N"),
                            active_motors_deg=q["geometry"]["motor_angles_deg"],theta_phi=q["geometry"]["theta_phi_deg"],
                            angle_margin_above_1_deg=m0["diagnostic_active_deg"],theta_margin_deg=m0["theta_deg"],
                            CoP_world_m=q["CoP_world_m"],CoP_margin_mm=m0["CoP_mm"],peak_pressure_kPa=q["peak_pressure_kPa"],
                            area_mm2=q["active_pressure_area_mm2"],friction=q["max_friction_utilization"],Cg_m=q["cg_m"],
                            torque_components=dict(contact=q["motor_ground_force_at_E_Nm"],couple=q["motor_ground_couple_about_E_Nm"],
                                                   gravity=q["motor_gravity_at_nominal_E_Nm"],foot_correction=q["motor_foot_gravity_transfer_Nm"]),
                            force=q["foot_load_N"],force_residual=q["force_error_N"],moment_residual=q["moment_error_Nm"],
                            cell_forces=q["pressure_and_traction_certificate"],independent=bool(v))
                    detail.append(r1)
                pair.append((side,x))
            r0.update(dict(pair))
            both=all(r0[side]["best"] is not None for side in SIDES)
            r0["known_bilateral_worst_Nm"]=max(peak(r0[side]["best"]["fit"]) for side in SIDES) if both else None
            r0["formal_both"]=set(verified[ide,event,tier])==set(SIDES)
            r0["independent_witnesses"]=verified[ide,event,tier]
            out.append(r0)
    tab("联合档位左右逐帧裕量与足踝矩.csv",detail)
    tab("联合档位未覆盖原因.csv",uncovered)
    tab("联合档位无解姿态及约束索引.csv",[
        dict(id=q["id"],event=q["event"],tier=q["pitch_cap_Nm"],side=q["side"],stage=q["stage"],
             pose=q["pose"],status=q["fit"]["status"],angle_excess=q["fit"].get("excess"),
             optimizer=q["optimizer"],lp_reason=q["fit"].get("reason"))
        for q in raw if not q["fit"]["accepted"]])

    tab("联合21_16_12_8档双侧矩阵.csv",[dict(
        id=q["id"],event=q["event"],pitch_cap=q["pitch_cap"],eligible=q["parent_eligible"],formal_both=q["formal_both"],
        worst_Nm=q["known_bilateral_worst_Nm"],
        R_Nm=peak(q["R"]["best"]["fit"]) if q["R"]["best"] else None,
        L_Nm=peak(q["L"]["best"]["fit"]) if q["L"]["best"] else None,
        R_status=q["R"]["status"],L_status=q["L"]["status"],
        R_leftover=q["R"].get("remaining_at_cap",{}),L_leftover=q["L"].get("remaining_at_cap",{}))
        for q in out])
    groups={(a["id"],a["event"],a["pitch_cap"]):a for a in out}
    gaps=[]
    for ide,event in product(configs(),EV):
        row=groups[ide,event,16]
        prior=groups[ide,event,21]
        known=[row[s]["best"] for s in SIDES]
        used=[prior[s]["best"] for s in SIDES]
        remaining=[row[s].get("remaining_at_cap") for s in SIDES]
        vals=[a["fit"]["peak_Nm"] if a else None for a in known]
        pitch=[float(abs(np.asarray(a["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()) if a else None for a in used]
        possible=[a["fit"]["unload_normal_N"] if a else None for a in remaining]
        gaps.append(dict(id=ide,event=event,formal_16=row["formal_both"],pitch_at_21_R_L_Nm=pitch,
             zero_at_16_peak_R_L_Nm=vals,zero_at_16_peak_over_R_L_Nm=[max(0.,v-CAP) if v is not None else None for v in vals],
             remaining_16_R_L_N=possible,remaining_16_status=[row[z].get("remaining_status") for z in SIDES],
             observations=[row[z]["status"] for z in SIDES]))
    tab("16档余载与21档实际Pitch配对归因.csv",gaps)
    dump("联合档位双侧证据汇总.json",out)
    return out


def core_tables(reg,main):
    points=main["points"]
    standing={r["id"]:r["fit"] for r in lines("九点800毫米验收.jsonl")}
    rows=[];axes=[]; geom=[];formal=[]
    for cfg in reg["configurations"]:
        id=cfg["id"];p=points[id];a=standing[id]
        b=a["mass_model"];geo=a.get("geometry",{});xyz=geo.get("centers_C_D_P_E_W_A_m")
        m=cfg["independent_mm"]
        geom.append(dict(id=id,**m,CE=m["CP"]+m["PE"],CP_over_CE=m["CP"]/(m["CP"]+m["PE"]),
                        W_A=[q[4:] for q in xyz] if xyz else None,
                        wheel_dim_mm=cfg["source_record"]["params"][5:10],mass_kg=b["total_kg"],full_mass=b["parts"],
                        first_moment_kgm=b["first_moment_kgm"],centre_of_mass=b["cg_m"],centre_fixed_y=b["fixed_body_com_y_m"],
                        rods_kg=b["rod_weights_both_kg"],budget_change_kg=b["chassis_redistribution_kg"],
                        remainder_kg=b["remaining_chassis_kg"],closure_checks=a.get("geometry_invariants"),
                        E0_pass=a["accepted"],E0_Nm=a.get("peak_Nm"),E0_force=a.get("foot_load_N"),
                        E0_Joints=geo.get("motor_angles_deg"),E0_theta_phi=geo.get("theta_phi_deg")))
        for e in ("remaining",*EV):
            k=p[e]
            formal.append(dict(id=id,OC_mm=m["OC"],PE_mm=m["PE"],event=e,independently_both=k.get("formal_both",k["worse"]==0.),
                               R=k["R"],L=k["L"],worse=k["worse"],headroom_Nm=CAP-k["worse"] if e!="remaining" and k["worse"] is not None else None,
                               E0_pass=p["E0"],source=k.get("origin")))
            for side in SIDES:
                z=k.get("proof_"+side)
                if z is None:continue
                q=z["fit"];g0=q["geometry"]
                axes.append(dict(id=id,event=e,side=side,pose=z["pose"],peak=q["peak_Nm"],source=z["source"],critical=q["critical_axis"],
                       ankle_signed_Nm=q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],CPE_reaction_Nm=q["reaction_on_CPE_at_axes_Nm"],
                       ankle_points=g0["ankle_origins_m"],ankle_directions=g0["ankle_axes_world"],motors_Nm=q["torques_Nm"],
                       motor_angles=g0["motor_angles_deg"],theta_phi=g0["theta_phi_deg"],contact_force_N=q["foot_load_N"],
                       cell_tractions=q["pressure_and_traction_certificate"],peak_pressure=q["peak_pressure_kPa"],
                       contact_area=q["active_pressure_area_mm2"],CoP_world=q["CoP_world_m"],
                       friction=q["max_friction_utilization"],margins=q["margins"],
                       rigid_closure=g0["ankle_closure_mm"],wheel_gaps=g0["W_A_floor_mm"],cg=q["cg_m"],power=z["power_balance"]))
    edges=branch_edges(points)
    tab("九点全精度尺寸轮心质量及800毫米.csv",geom)
    tab("九点正式双侧两事件与余载.csv",formal)
    tab("九点正式左右单足详细同帧证据.csv",axes)
    tab("十二条邻边逐事件差值.csv",edges)
    raw=lines("九点正式筛选逐案.jsonl")
    tab("主筛失败及止限索引.csv",[dict(id=q["id"],event=q["event"],side=q["side"],stage=q["stage"],pose=q["pose"],
             status=q["fit"]["status"],optimizer=q["outer"]) for q in raw if not q["fit"]["accepted"]])
    return geom,edges


def wheel_table():
    rows=[]
    for q in lines("450四轮及双脚收纳见证.jsonl"):
        fit=q.get("fit") or {};proxy=q.get("proxy") or {}
        ft=fit.get("aux_force_per_side_N")
        rows.append(dict(id=q["id"],grade=q["grade"],angle=q.get("tested_deg"),status=q["status"],
                        passed=fit.get("accepted",False),base_pitch=q.get("base_pitch_deg"),delta=q.get("delta_from_level_deg"),
                        sole=proxy.get("sole_mm"),signed_proxy=proxy.get("min_sole_proxy_mm"),
                        lower_bound=min(np.ravel(proxy["sole_wheel_lower_each"])) if "sole_wheel_lower_each" in proxy else None,
                        min_rod_proxy=proxy.get("worst_named_proxy"),active_margin=fit.get("angle_deg"),
                        peak=fit.get("peak_Nm"),aux_force_N=[r[2] for r in ft] if ft else None,
                        wheel_motor_Nm=fit.get("W_drive_out_Nm"),model=q.get("source"),miss_mm=q.get("missing_mm")))
    tab("O4P3与候选450毫米收纳矩阵.csv",rows)
    return rows


def plot(points,diag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lookup={(r["id"],r["event"],r["pitch_cap"]):r for r in diag}
    fig,ax=plt.subplots(2,2,figsize=(8.7,7.),layout="constrained")
    for i,event in enumerate(EV):
        for j0 in range(2):
            a=ax[i,j0];lookup_a=lambda id:(points[id][event]["worse"],points[id][event]["formal_both"]) if j0==0 else (
                lookup[id,event,16]["known_bilateral_worst_Nm"],lookup[id,event,16]["formal_both"])
            ids=[[f"O{x}P{y}" for y in ARM] for x in ARM]
            values=[[lookup_a(id)[0] for id in cols] for cols in ids]
            grid=np.array([[np.nan if z is None else z for z in row] for row in values])
            im=a.imshow(grid,cmap="YlGnBu_r")
            for r,line in enumerate(ids):
                for k,name in enumerate(line):
                    v,ok=lookup_a(name)
                    a.text(k,r,f(v)+("*" if ok else ""),ha="center",va="center",
                           bbox=dict(facecolor="white",alpha=.78,edgecolor="none"),color="#642634" if ok else "#233246")
            a.set(title=("Ground zero-load" if event=="ground" else "Swing sole 5 mm high")+(" / main" if j0==0 else " / joint Pitch 16 N·m"),
                  xticks=range(3),xticklabels=list(map(lambda v:f"−{v}%",ARM)),xlabel="PE",
                  yticks=range(3),yticklabels=list(map(lambda v:f"−{v}%",ARM)),ylabel="OC")
            fig.colorbar(im,ax=a,shrink=.62)
    fig.suptitle("Peak over eight robot actuators, worse side (N·m) · * verified independently on both feet")
    fig.savefig(HERE/"正式及联合16档九点热图.png",dpi=171)
    plt.close(fig)




def render(main,diag,wheel,edges,actual,counts,summary):
    pts=main["points"];rank=read("450代表点及选择理由.json")
    jn={(r["id"],r["event"],r["pitch_cap"]):r for r in diag}
    named=[r["id"] for r in read("执行登记与输入指纹.json")["configurations"]]
    two=[x for x in named if all(pts[x][e]["formal_both"] for e in EV)]
    at16=summary["both_events_16"]
    agree=read("回归及阶段关口.json")
    ground=sorted((pts[id]["ground"]["worse"],id) for id in named if pts[id]["ground"]["worse"] is not None)
    air=sorted((pts[id]["air"]["worse"],id) for id in named if pts[id]["air"]["worse"] is not None)
    top16=sorted((max(jn[id,e,16]["known_bilateral_worst_Nm"] for e in EV),id)
                 for id in named if all(jn[id,e,16]["known_bilateral_worst_Nm"] is not None for e in EV))
    distinct={}
    for id in named:
        for e in EV:
            a=jn[id,e,16]["independent_witnesses"]
            if len(a)!=2:continue
            vals=list(a.values())
            main_data=[x["fit"] for x in vals]
            def max_axis(k):return max(abs(np.asarray(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,k]).max() for x in main_data)
            distinct[id,e]=dict(roll=max_axis(0),pitch=max_axis(1),yaw=max_axis(2),
               minimum_cop=min(x["margins"]["CoP_mm"] for x in main_data),
               pressure=max(max(x["peak_pressure_kPa"]) for x in main_data),
               active=max(max(abs(np.asarray(x["geometry"]["motor_angles_deg"]).ravel())) for x in main_data),
               theta=min(x["margins"]["theta_deg"] for x in main_data),
               peak=max(x["peak_Nm"] for x in main_data),
               critical=max((x["peak_Nm"],x["critical_axis"]) for x in main_data)[1])
    tab("16档独立最大负荷与最小裕量.csv",[dict(id=a,event=b,**v) for (a,b),v in distinct.items()])
    msg=f"""# Paraxis OC／PE 有限扩展网格及足踝联合裕量专项结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

15 kg 下，**{len(two)}／9 个尺寸**取得正式触地与离地 5 mm 两种事件的双侧单足见证。**{len(at16)}／9 个尺寸**在同帧同时满足腿部 11.16 N·m、80 kPa、主动角预留 1°、双脚绝对 Pitch ≤16 N·m，并获得两种事件的左右独立复核。整机维持 **0 晋级**。

"""
    if ground and air:
        msg+=f"正式触地的最低已知较差侧峰值为 **{ground[0][0]:.3f} N·m**（{ground[0][1]}），离地 5 mm 对应 **{air[0][0]:.3f} N·m**（{air[0][1]}）。"
    if at16:
        chosen=min(at16,key=lambda id:max(distinct[id,e]["peak"] for e in EV))
        msg+=f"16 档优先点 **{label(chosen)}** 的两种事件峰值为 **{distinct[chosen,'ground']['peak']:.3f}／{distinct[chosen,'air']['peak']:.3f} N·m**，同时需要最大绝对踝 Roll **{max(distinct[chosen,e]['roll'] for e in EV):.3f} N·m**。"
    elif top16:
        v,id=top16[0]
        msg+=f"16 档同时覆盖两种事件的试案中，**{id}** 的较差侧触地／离地 5 mm 峰值为 **{jn[id,'ground',16]['known_bilateral_worst_Nm']:.3f}／{jn[id,'air',16]['known_bilateral_worst_Nm']:.3f} N·m**，最大超额 **{max(0.,v-CAP):.3f} N·m**。"
    msg+=f"""

## 一、基准关口与模型

前序文件及签批的 SHA-256 已核对。O4P4 正式触地、离地 5 mm 和 21 N·m 联合见证按原姿态各重建两侧，最大峰值差 **{max(abs(x['delta_Nm']) for x in agree['O4P4']):.3e} N·m**。O4P3 水平板轮代理净距为 **−10.182 mm**，20／39 mm 的首个样点复现为 **+86°／+92°**。

九点固定 OD、DP、CP，OC 和 PE 各按原 C021 全精度缩短 4%、5%、6%。更新 CE、CP/CE、杆质量及 W／A 位置，原装配分支、关节坐标、上下部约束保持各自原定义。总质量为 15 kg，0.650 kg 电池和剩余机身质心位于体坐标 (0,0,75) mm。未引入横向质量偏置。八台关节中心从前序归档读取。足踝采用 14 mm 偏置 Roll-first、Yaw 锁定，本地地面与重力扳手只经 CPE 回传一次。每一左右独立支撑工况保留 147.15 N、实际 5 mm 压力单元、μ=0.45、CoP 5 mm 留边、地面无穿透和无滑移锚定。

{link('原姿态回归','回归及阶段关口.json')} · {link('全精度杆长、轮心、质量与 800 mm','九点全精度尺寸轮心质量及800毫米.csv')} · {link('份额、角域及种子','执行登记与输入指纹.json')}

## 二、九点正式筛选和十二条邻边

| 几何 | 800 mm E0 | 正式限幅较差侧余载（N） | 触地零载峰值（N·m） | 离地 5 mm 峰值（N·m） |
|---|---|---:|---:|---:|
"""
    for id in named:
        p=pts[id]
        msg+=f"| {id} | {'通过' if p['E0'] else '未取得'} | {f(p['remaining']['worse'])} | "+ " | ".join(
                   f(p[e]["worse"])+(" ✓" if p[e]["formal_both"] else "") for e in EV)+" |\n"
    msg+="\n✓ 表示左右均有正式独立见证。主筛先用相同来源的归档姿态，再按相同姿态域和优化上限分别重选。若最好的已知姿态来自另一侧，镜像提供种子，仍重新组装该侧的压力和八轴映射。最高仅到 −6% 的点，结论对应实际计算的姿态。\n"
    for e in EV:
        end=[v for v in edges if v["event"]==e and ((v["to_id"][1]=="6" and v["axis"]=="OC") or (v["to_id"][3]=="6" and v["axis"]=="PE"))]
        # Six changes of the varied dimension from −5% to −6%.
        improved=sum(v["delta_worst"] is not None and v["delta_worst"]< -1e-6 for v in end)
        confirmed=sum(v["event"]==e and v["from_pass"] and v["to_pass"] for v in edges)
        msg+=f"\n- {ENAMES[e]}的十二条邻边中，双端正式通过 **{confirmed}** 条。进入 −6% 的六条边中，较差侧峰值继续下降 **{improved}** 条。"
    msg+=f"""

{link('九点正式矩阵','九点正式双侧两事件与余载.csv')} · {link('同帧反作用与压力网格','九点正式左右单足详细同帧证据.csv')} · {link('十二条邻边逐事件对照','十二条邻边逐事件差值.csv')} · {link('双侧镜像残差','正式左右镜像残差.csv')} · {link('四项九点热图','正式及联合16档九点热图.png')}

## 三、21／16／12／8 N·m 联合裕量

每个正式合格点和事件先复配 16 档，再用 21 档及已归档的低 Pitch 代表作为不同初值。80 kPa 压力按每格实际法向力和原有效面积计算。八轴正式持续参考 11.16 N·m，强制零载时若峰值超额则仅列归因。触地缺口另作同姿态限腿矩余载，并在必要时有限重选。12 档以该事件的双侧 16 档独立见证为前提，8 档以 12 档为前提。下表数值为两侧分别求解后的较差值，✓ 表示通过且完成独立反作用复核。

| 几何 | 21 档触地／5 mm（N·m） | 16 档触地／5 mm（N·m） | 12 档触地／5 mm（N·m） | 8 档触地／5 mm（N·m） |
|---|---|---|---|---|
"""
    for id in named:
        msg+=f"| {id} | "+" | ".join("／".join(f(jn[id,e,t]["known_bilateral_worst_Nm"])+
                (" ✓" if jn[id,e,t]["formal_both"] else "") for e in EV) for t in LEVEL_CAPS)+" |\n"
    if distinct:
        msg+="\n| 16 档独立通过 | 事件 | 临界腿轴／峰值（N·m） | 最大绝对踝 Roll／Pitch／Yaw（N·m） | CoP 裕量（mm） | 峰值压力（kPa） | 主动角再裕量／θ 裕量（°） |\n|---|---|---|---|---:|---:|---|\n"
        for (id,e),q in distinct.items():
            msg+=f"| {id} | {ENAMES[e]} | {q['critical']}／{f(q['peak'])} | {join([q['roll'],q['pitch'],q['yaw']])} | {f(q['minimum_cop'])} | {f(q['pressure'])} | {f(49.-q['active'],6)}／{f(q['theta'])} |\n"
    else:
        msg+="\n16 档尚未取得任一事件的双侧独立见证，12／8 档保留逐级停点。\n"
    if top16:
        id=top16[0][1]
        msg+="\n| 临界代表 | 事件 | 16 档峰值／超额（N·m） | 16 档最大绝对踝 Roll／Pitch／Yaw（N·m） | 21 档实际最大绝对 Pitch（N·m） |\n|---|---|---|---|---:|\n"
        for e in EV:
            z=jn[id,e,16]
            pair=[z["R"]["best"]["fit"],z["L"]["best"]["fit"]]
            lim=max(peak(r) for r in pair)
            joints=np.max(abs(np.asarray([r["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"] for r in pair])),axis=(0,1))
            u=jn[id,e,21]
            pitch21=max((float(abs(np.asarray(u[side]["best"]["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max())
                for side in SIDES if u[side]["best"]),default=None)
            msg+=f"| {id} | {ENAMES[e]} | {f(lim)}／{f(max(0.,lim-CAP))} | {join(joints)} | {f(pitch21)} |\n"
        q=jn[id,"ground",16]
        known=[q[i]["remaining_at_cap"]["fit"]["unload_normal_N"] for i in SIDES if q[i].get("remaining_at_cap")]
        if len(known)==2:
            msg+=f"\n{id} 在触地代表姿态及已复核重选中，双侧的最小已知限幅余载为 **{join(known)} N**。\n"
    li=[r for r in summary["tier_both"] if r["tier"] in (12,8)]
    msg+=f"""
12／8 档独立通过的几何与事件记录共 **{len(li)}** 条。表中的空项保留原因，区分上级门槛未通过、固定姿态超窗、压力分配不可行及有限重选未取得结果。单足和双足余载分别采用各自的接触约束。关节轴矩为理想保持需求，实体持续能力待核。

{link('逐级与双侧缺口','联合21_16_12_8档双侧矩阵.csv')} · {link('16 档邻边差值','联合16档十二邻边差值.csv')} · {link('主动角、逐格压力及踝轴反作用','联合档位左右逐帧裕量与足踝矩.csv')} · {link('门槛及未覆盖项','联合档位未覆盖原因.csv')} · {link('临界姿态独立压力和虚功','代表点临界档独立压力及虚功复核.json')} · {link('16 档复核余量','16档独立最大负荷与最小裕量.csv')} · {link('16 档余载与 21 档 Pitch','16档余载与21档实际Pitch配对归因.csv')} · {link('代表点 21 档配对重选','联合21档代表点配对重选.json')} · {link('最佳代表的 16 档余载重选','最佳代表16档限幅余载重选.json')} · {link('联合档位求解原始记录','联合档位逐姿态证据.jsonl')} · {link('阻断时的原姿态和缺角','联合档位无解姿态及约束索引.csv')}

## 四、450 mm 四轮定姿与收纳

代表点为 **{', '.join(rank['ids'])}**。O4P3 为轮式对照，O4P4 为承载基准。保持水平机身、四轮接地、每只辅轮至少 10 N、主轮 ±4 N·m 轮矩与原分带接触。−100° 到 +100° 按 2° 采样，以最小绝对角获得两侧各达到 20／39 mm 的定姿。净距下界包含足板采样覆盖半径。

| 几何 | 目标 | 四轮配载 | 双脚净空（mm） | 板轮代理／保守下界（mm） | 绝对 Pitch（°） | 相对水平足板（°） |
|---|---|---|---|---|---|---|
"""
    for w in wheel:
        msg+=f"| {w['id']} | {'水平足板' if w['grade']==0 else str(w['grade'])+' mm'} | {'通过' if w['passed'] else w['status']} | {join(w['sole'])} | {f(w['signed_proxy'])}／{f(w['lower_bound'])} | {join(w['base_pitch']) if w['angle'] is None else f(w['angle'])} | {join(w['delta'])} |\n"
    msg+=f"""
450 mm 结果是四轮独立定姿，机械可执行角域、止挡和连续板轮扫掠仍待实体证据。轮式几何不自动继承足式端点的承载通过标签。

{link('450 mm 代表点登记','450代表点及选择理由.json')} · {link('双脚净空和正负角差','O4P3与候选450毫米收纳矩阵.csv')} · {link('四轮载荷明细','450四轮及双脚收纳见证.jsonl')}

## 五、预算与停点

本专项使用 **{len(actual)}／800** 次求解，第六轮累计 **{OLD+len(actual):,}／24,000** 次。分包实际调用为 { '、'.join(f'{k} {counts[k]}' for k in LIMIT) }。模拟几何止于 −6%，端点附近的连续尺寸、工况路径及实体包装需各自验证。现提交三方联合审核。

{link('验收与追溯','验收与追溯.json')} · {link('原始调用账','合并调用账.jsonl')} · {link('失败索引','主筛失败及止限索引.csv')} · {link('复现说明','复现说明.md')} · {link('输出文件指纹','结项文件_SHA256.json')}
"""
    (HERE/TITLE).write_text(msg,encoding="utf8")




def actual_ledger():
    per=Counter(x["package"] for x in calls())
    actual=calls()
    assert all(per[k]<=v for k,v in LIMIT.items()) and len(actual)<=800
    for xx in {p["file"] for p in actual}:
        a=[q["call"] for q in actual if q["file"]==xx]
        assert a==list(range(1,len(a)+1))
    count=Counter(r["point"] for r in actual if r["package"]=="screen")
    assert max(count.values())<=22 and len(count)==9
    for i,row in enumerate(actual,1):
        emit("合并调用账.jsonl",dict(specialty_call=i,R6_total=OLD+i,**row))
    return actual,per,count


def write_audit(data,formal,proof,wheel):
    if not read("回归及阶段关口.json")["pass_all"]:raise RuntimeError("regression required")
    k={r["id"]:r for r in data};assert len(k)==9
    for row in data:
        assert abs(row["mass_kg"]-15.)<=1e-9 and abs(row["centre_fixed_y"])<=1e-9
    assert len({(r["id"],r["event"],r["side"]) for r in formal["critical_cap_replays"]})==len(formal["critical_cap_replays"])
    for a in formal["critical_cap_replays"]:
        b=a["fit"];i=0 if a["side"]=="R" else 1
        if not b["accepted"]:continue
        assert max(abs(np.asarray(b["foot_load_N"])[i]))<=1.e-5
        assert abs(b["foot_load_N"][1-i][2]-147.15)<=1e-5
        assert b["force_error_N"]<=1e-5 and b["moment_error_Nm"]<=1e-6
        assert b["peak_Nm"]<=CAP+1e-7 and b["geometry"]["ankle_closure_mm"]<=.05
    passed=defaultdict(set)
    for r in proof:
        if not r["independent_accept"]:continue
        q=r["fit"];tier=r["pitch_cap_Nm"];i=0 if r["side"]=="R" else 1
        assert q["force_error_N"]<=1e-5 and q["moment_error_Nm"]<=1e-6
        assert q["peak_Nm"]<=CAP+1e-7 and max(abs(np.asarray(q["foot_load_N"])[i]))<=1.e-5
        assert abs(q["foot_load_N"][1-i][2]-147.15)<=1.e-5
        assert max(q["peak_pressure_kPa"])<=80.+1.e-6
        assert np.abs(np.asarray(q["geometry"]["motor_angles_deg"])).max()<=49.+1.e-7
        assert np.abs(np.asarray(q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()<=tier+1.e-7
        assert q["geometry"]["ankle_closure_mm"]<=.05
        for x in q["pressure_and_traction_certificate"]:
            assert x["pressure_kPa"]<=80.+1e-6
            assert abs(x["pressure_kPa"]-100.*x["force_N"][2]/x["normal_cap_N"])<1.e-7
        passed[r["id"],r["event"],tier].add(r["side"])
    for (id,e,tier),sides in list(passed.items()):
        if tier in (12,8):
            assert passed[id,e,16 if tier==12 else 12]==set(SIDES)
    for a in wheel:
        if a["passed"]:
            assert min(a["aux_force_N"])>=10.-1e-7
            assert max(abs(v) for v in a["wheel_motor_Nm"])<=4.+1e-7
            if a["grade"]>0:assert min(a["sole"])>=a["grade"] and a["lower_bound"]>=0.
    return [dict(id=id,event=e,tier=tier) for (id,e,tier),sides in passed.items() if sides==set(SIDES)]


def main():
    reg=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(a))==b for a,b in reg["input_sha"].items())
    assert all(n.digest(PRE/k)==v for k,v in n.read_json(PRE/"结项文件_SHA256.json").items())
    cross=read("代表点临界档独立压力及虚功复核.json")
    assert all(a.get("matched",False) or a["status"]!="0" and a["status"]!=0 for a in cross)
    formal=read("九点正式独立验收.json")
    scenarios=lines("联合档位逐姿态证据.jsonl")+read("联合21档代表点配对重选.json")+read("最佳代表16档限幅余载重选.json")
    proof=lines("联合档位独立复核.jsonl")
    geom,edges=core_tables(reg,formal)
    assert len(edges)==36 and len({(a["from_id"],a["to_id"]) for a in edges})==12
    diag=joint_summary(formal["points"],scenarios,proof)
    ds={(q["id"],q["event"]):q for q in diag if q["pitch_cap"]==16}
    joint_edges=[]
    for r in edges:
        event=r["event"]
        if event not in EV:continue
        a,b=(ds[r[name],event] for name in ("from_id","to_id"))
        av=a["known_bilateral_worst_Nm"];bv=b["known_bilateral_worst_Nm"]
        joint_edges.append(dict(from_id=r["from_id"],to_id=r["to_id"],axis=r["axis"],event=event,
           from_worse_Nm=av,to_worse_Nm=bv,delta_Nm=(bv-av if av is not None and bv is not None else None),
           from_pass=a["formal_both"],to_pass=b["formal_both"],
           from_R_L_status=[a[side]["status"] for side in SIDES],to_R_L_status=[b[side]["status"] for side in SIDES]))
    tab("联合16档十二邻边差值.csv",joint_edges)
    wheel=wheel_table()
    result=write_audit(geom,formal,proof,wheel)
    plot(formal["points"],diag)
    tall,ct,per=actual_ledger()
    md=dict(previous=OLD,used=len(tall),total_R6=OLD+len(tall),packages=dict(ct),limits=LIMIT,
            per_point_formal=per,formal={e:[id for id,r in formal["points"].items() if r[e]["formal_both"]] for e in EV},
            both_events_16=[id for id in configs() if all(any(t["id"]==id and t["event"]==e and t["tier"]==16 for t in result) for e in EV)],
            tier_both=result,promoted=0,config_count=len(geom),edges=12,verified_independent_joint=len(proof),
            original_input_hashes=reg["input_sha"],runtime={k:version(k) for k in ("scipy","numpy","matplotlib")},
            stopped_at="−6% endpoints, sign-off next")
    dump("验收与追溯.json",md)
    (HERE/"复现说明.md").write_text("""# 复现说明

保留同级前序只读目录，另在方案 B 下建新目录。环境版本见《验收与追溯.json》。设 OPENBLAS_NUM_THREADS=1、OMP_NUM_THREADS=1，按 Python UTF-8 模式运行。

先运行 import x_core as x; x.register(); x.replay()，再依次运行 x_screen.py screen、x_screen.py verify、x_diag.py、x_wheel.py、x_near.py、x_partial.py 和 x_report.py。复算原报告仅需原逐案记录及日志，运行汇总脚本即可。输出使用排他写入，需要在空工作副本验证。

原压力模型的点元 capacity 元数据对应 100 kPa 面积换算。诊断只在 LP 修改每格法向上界，报告压力按真实格法向力和原单元面积计算。收纳角为扫描样点，不连续插值。筛选每个几何上限 22 次，每次外层迭代限制和初值登记在案。
""",encoding="utf8")
    render(formal,diag,wheel,edges,tall,ct,md)
    m0={a.name:n.digest(a) for a in HERE.iterdir() if a.is_file() and a.name!="结项文件_SHA256.json"}
    dump("结项文件_SHA256.json",m0)
    refs=re.findall(r"\]\(<([^>]+)>\)",(HERE/TITLE).read_text(encoding="utf8"))
    assert len(refs)>18 and all(Path(a).is_file() for a in refs)
    print("final",len(m0),len(tall),dict(ct),md["both_events_16"],md["tier_both"],flush=True)


if __name__=="__main__":main()

