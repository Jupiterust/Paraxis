"""Generate joined ledgers, exact witness tables and the bounded-grid report."""
from collections import defaultdict
from importlib.metadata import version
from grid_screen import *
from grid_diag import MODES

TITLE="Paraxis_组合1附近OC与PE定向局部网格专项结项报告.md"
EV_NAME={"remaining":"限幅余载","ground":"触地零载","air":"离地 5 mm 零载"}


def fmt(x,prec=3):
    return "—" if x is None else f"{x:.{prec}f}"
def link(label,name):
    return f"[{label}](<{(HERE/name).resolve().as_posix()}>)"
def xy(id):
    return int(id[1]),int(id[3])


def formal_e0(id,results):return results[id]["E0_pass"]


def compile_grid(reg,pts):
    e0={r["id"]:r for r in lines("九点E0站立.jsonl")}
    dims=[]
    result=[]
    cases=[]
    for cf in reg["configurations"]:
        key=cf["id"]
        root=e0[key]["result"]
        zz=root.get("geometry",{}).get("centers_C_D_P_E_W_A_m")
        mass=root.get("mass_model",{})
        info=cf["independent_mm"]
        dims.append(dict(id=key,percent_OC=-xy(key)[0],percent_PE=-xy(key)[1],**info,
           CE_mm=info["CP"]+info["PE"],CP_over_CE=info["CP"]/(info["CP"]+info["PE"]),
           w_r_A_r_mm=[cf["source_record"]["params"][5],cf["source_record"]["params"][8]],
           W_and_A_world_m=[y[4:] for y in zz] if zz else None,
           rods_both_kg=mass.get("rod_weights_both_kg"),remaining_chassis_kg=mass.get("remaining_chassis_kg"),
           compensated_chassis_kg=mass.get("chassis_redistribution_kg"),
           first_moment_kgm=mass.get("first_moment_kgm"),kg=mass.get("total_kg"),
           fixed_body_cg_y=mass.get("fixed_body_com_y_m"),all_parts=mass.get("parts"),
           E0_pass=root["accepted"],E0_status=root["status"],E0_peak_Nm=root.get("peak_Nm"),
           E0_active_deg=root.get("geometry",{}).get("motor_angles_deg"),
           E0_theta_phi_deg=root.get("geometry",{}).get("theta_phi_deg"),
           E0_signed_ankle_axis_Nm=root.get("ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"),
           E0_leg_torques=root.get("torques_Nm"),closure_and_E0_geometry=root.get("geometry_invariants")))
        for ev in EVENTS:
            row=pts[key][ev]
            extra={}
            for side in ("R","L"):
                h=row.get("proof_"+side)
                if not h:continue
                q=h["fit"];g=q["geometry"]
                points=q["pressure_and_traction_certificate"]
                extra[side]=dict(peak=q["peak_Nm"],axis=q["critical_axis"],ankle=q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                      margin=q["margins"],foot=q["foot_load_N"],physical_support=f"{side} sole; four wheels unloaded")
                active=[p for p in points if float(p["force_N"][2])>0.]
                cases.append(dict(id=key,event=ev,side=side,pose=h["pose"],trace=h["source"],source=h["method"],
                        accepted=h["independent_accept"],metric=cv.value(q,ev),estimated_cg_m=q["cg_m"],
                        loaded_foot_resultants_N=q["foot_load_N"],pressure_kPa=q["peak_pressure_kPa"],
                        contact_cells=active,contact_areas_mm2=q["active_pressure_area_mm2"],
                        CoP_world_m=q["CoP_world_m"],friction_utilization=q["max_friction_utilization"],
                        ankle_Roll_Pitch_Yaw_Nm=q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                        opposite_CPE_Nm=q["reaction_on_CPE_at_axes_Nm"],axes=g["ankle_axes_world"],origins=g["ankle_origins_m"],
                        peak_Nm=q["peak_Nm"],critical=q["critical_axis"],eight_Nm=q["torques_Nm"],motor_angles=g["motor_angles_deg"],
                        theta_phi_deg=g["theta_phi_deg"],torque_and_geometry_margins=q["margins"],
                        closure_mm=g["ankle_closure_mm"],wheel_ground_mm=g["W_A_floor_mm"], force_residual=q["force_error_N"],
                        moment_residual=q["moment_error_Nm"],work_residual=h["power_balance"]["combined_peak_error_Nm"]))
            result.append(dict(id=key,event=ev,OC_mm=info["OC"],PE_mm=info["PE"],
                          worse=row["worse"],R=row["R"],L=row["L"],R_minus_L=row["diff_R_minus_L"],
                          both_pass=row["formal_both"],per_side=extra,E0=formal_e0(key,pts)))
    tab("九点全精度尺寸轮心及质量账.csv",dims)
    tab("九点三事件正式验收表.csv",result)
    tab("正式双侧见证与同帧裕量.csv",cases)
    return dims,result,cases


def diagnostic_table(diags,reps):
    out=[];grouped=defaultdict(list)
    for k in diags:
        if not k.get("condition"):continue
        q=k["result"]
        moment=q.get("ideal_on_foot_axis_Roll_Pitch_Yaw_Nm")
        f=dict(point=k["id"],side=k["side"],event=k["event"],condition=k["condition"],stage=k["stage"],
             pressure_cap_kPa=k["limits"][0],angle_limit_deg=k["limits"][1],pitch_limit_Nm=k["limits"][2],
             status=q["status"],accepted=q["accepted"],pose=k["pose"],source=k["source"],
             peak=q.get("peak_Nm"),excess_Nm=q.get("leg_over_continuous_Nm"),
             left_or_right_unload_N=q.get("unload_normal_N"),zero_under_formal_cap=q.get("formal_zero_pass"),
             critical_axis=q.get("critical_axis"),angle_excess_by_motor=q.get("excess"),signed_Roll_Pitch_Yaw_Nm=moment,
             CPE_axis_reaction=q.get("reaction_on_CPE_at_axes_Nm"),pressure_kPa=q.get("peak_pressure_kPa"),
             CoP_world=q.get("CoP_world_m"),margins=q.get("margins"),outer=k.get("outer"))
        out.append(f)
        grouped[k["id"],k["event"],k["condition"],k["stage"]].append(f)
    tab("诊断轴矩压力与角窗矩阵.csv",out)
    wide=[]
    for (key,event,recipe,stage),rr in grouped.items():
        best={k:next((q for q in rr if q["side"]==k and q["accepted"]),None) for k in ("R","L")}
        data=[]
        for side in ("R","L"):
            q=best[side]
            data.append((q["left_or_right_unload_N"] if event=="remaining" else q["peak"]) if q is not None else None)
        wide.append(dict(id=key,event=event,condition=recipe,stage=stage,covered=[q["side"] for q in rr],
                         status_R=next((q["status"] for q in rr if q["side"]=="R"),None),
                         status_L=next((q["status"] for q in rr if q["side"]=="L"),None),
                         value_R=data[0],value_L=data[1],worse=max(data) if None not in data else None,
                         formal_both=bool(None not in data and (max(data)<=1e-5 if event=="remaining" else max(data)<=CAP+1e-7))))
    tab("代表诊断双侧汇总.csv",wide)
    omissions=[]
    for key,event,recipe,side in product(reps,EVENTS,MODES,("R","L")):
        planned=any(q["point"]==key and q["side"]==side and q["event"]==event and q["condition"]==recipe for q in out)
        if not planned:omissions.append(dict(id=key,event=event,condition=recipe,side=side,status="not covered by preregistered capped allocation"))
    tab("诊断未覆盖工况.csv",omissions)
    return wide


def wheel_table(raw):
    rows=[]
    for q in raw:
        r=q.get("static",{});p=q.get("proxy",{})
        f=r.get("aux_force_per_side_N")
        rows.append(dict(id=q["id"],root=q.get("root"),kind=q.get("mode"),grade_mm=q.get("grade"),
               status=q["status"],verified_equilibrium=r.get("accepted",False),
               pitch=q.get("pitch_deg",q.get("intrinsic_pitch_deg")),delta_pitch=q.get("delta_from_level_deg"),
               foot_gap_mm=p.get("sole_mm"),wheel_proxy_signed_mm=p.get("min_sole_proxy_mm"),
               conservative_mm=min(np.ravel(p["sole_wheel_lower_each"])) if p else None,
               aux_normals_N=np.asarray(f)[:,2] if f is not None else None,
               leg_peak_Nm=r.get("peak_Nm"),traction_Nm=r.get("W_drive_out_Nm"),
               max_gap_mm=float(abs(np.asarray(r["wheel_gap_mm"])).max()) if r.get("wheel_gap_mm") is not None else None,
               ideal_pitch_or_stop_load_Nm=r.get("local_ideal_ankle_held_torque_Nm"),
               minimum_unachieved_gap_mm=q.get("gap_mm"),
               geometry_proxy_critical=p.get("worst_named_proxy")))
    tab("450轮式端点及收纳矩阵.csv",rows)
    return rows


def shown(n):
    return fmt(n)


def figure(pts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(11.5,4.),layout="constrained")
    for c,event,label in zip(ax,EVENTS,("Minimum residual (N)","Zero load on floor (N·m)","Off floor by 5 mm (N·m)")):
        v=[[pts[f"O{x}P{y}"][event]["worse"] for y in LEVELS] for x in LEVELS]
        g=np.asarray([[np.nan if x is None else x for x in r] for r in v])
        im=c.imshow(g,cmap="YlGnBu_r")
        for i,k in enumerate(LEVELS):
            for z,l in enumerate(LEVELS):
                q=pts[f"O{k}P{l}"][event]
                c.text(z,i,fmt(q["worse"])+("*" if q["formal_both"] else ""),ha="center",va="center",
                        fontsize=11,color="#701d23" if q["formal_both"] else "#241d22",
                        bbox=dict(facecolor="white",edgecolor="none",alpha=.72,pad=2))
        c.set(title=label,xticks=range(3),xticklabels=["−2%","−3%","−4%"],yticks=range(3),
              yticklabels=["−2%","−3%","−4%"],xlabel="PE relative to C021",ylabel="OC relative to C021")
        fig.colorbar(im,ax=c,shrink=.64)
    fig.suptitle("C021 local OC/PE grid, 15 kg · * independently verified on both feet")
    fig.savefig(HERE/"九点三工况热图.png",dpi=175)
    plt.close(fig)




def write_report(reg,pts,edges,diags,wh,bill,fig_data,summary):
    reps=read("代表点及诊断初值登记.json")
    lead=reps["lead"]
    oldedge=read("回归及闭环关口.json")
    e0count=sum(q["E0_pass"] for q in pts.values())
    totals={e:sum(q[e]["formal_both"] for q in pts.values()) for e in EVENTS}
    pair={e:sum(z["event"]==e and z["label"]=="both_formal" for z in edges) for e in EVENTS}
    name=lambda q:"组合 1（O3P3）" if q==MID else f"OC −{xy(q)[0]}%／PE −{xy(q)[1]}%（{q}）"
    q=pts[lead]
    rows=[q["ground"]["proof_"+side] for side in ("R","L") if q["ground"]["proof_"+side]]
    axis=max((x["fit"]["peak_Nm"],x["fit"]["critical_axis"]) for x in rows)[1] if rows else "—"
    pitch=max((abs(np.asarray(x["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max() for x in rows),default=None)
    mi=lambda k:min((r["fit"]["margins"][k] for r in rows),default=None)
    ground_limit=-(q["ground"]["worse"]-CAP) if q["ground"]["worse"] is not None else None
    out=f"""# Paraxis 组合 1 附近 OC／PE 定向局部网格专项结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

9 套几何中 **{e0count} 套通过 800 mm 水平平齐站立**。在 15 kg、各腿轴 11.16 N·m 条件下，触地零载有 **{totals['ground']}／9** 点独立通过双侧复核，离地 5 mm 零载有 **{totals['air']}／9** 点。两相邻样点同时通过的边分别有 **{pair['ground']}／12** 和 **{pair['air']}／12** 条。结果适用于已查端点和尺寸，整机维持 **0 晋级**。

代表点 **{name(lead)}** 的较差侧余载 **{fmt(q['remaining']['worse'])} N**，触地零载 **{fmt(q['ground']['worse'])} N·m**，左或右待卸载脚离地 5 mm 的零载峰值 **{fmt(q['air']['worse'])} N·m**。触地代表的临界腿轴为 **{axis}**，相对 11.16 N·m 的腿轴裕量为 **{fmt(ground_limit)} N·m**，所需最大绝对踝 Pitch **{fmt(pitch)} N·m**。CoP、网格压力及主动角最小裕量分别为 **{fmt(mi('CoP_mm'))} mm、{fmt(mi('pressure_kPa'))} kPa、{fmt(mi('active_deg'),6)}°**。这些裕量与该帧同一组接触解对应。

## 一、回归与相同模型

按签批的 SHA-256 验证任务书和前序指纹。原 C021 与组合 1 均用前序两侧独立见证的原姿态重建。下表使用较差侧。新网格中心与这些历史哨点分开记账。

| 归档方案 | 限幅余载（N） | 触地零载（N·m） | 离地 5 mm（N·m） |
|---|---:|---:|---:|
"""
    for row in oldedge["tests"]:
        arr=[max(cv.value(z["proof"]["fit"],event) for z in row["same_pose"] if z["proof"]["event"]==event) for event in EVENTS]
        out+=f"| {row['old_id']} | {fmt(arr[0])} | {fmt(arr[1])} | {fmt(arr[2])} |\n"
    out+=f"""
两侧杆组应用同一套几何；OC 和 PE 各按原 C021 全精度尺寸 ×0.98／0.97／0.96。固定 OD、DP、CP，重建 CE 及 CP/CE，检核 C–P–E 共线、原闭环根和有向腿面法线。轮组沿用原 W／A 定位关系及刚性分带。15 kg 含八台 0.780 kg 关节、0.650 kg 电池，电池及剩余机身在 (0,0,75) mm。杆质量随尺寸重算并由该机身预算抵销，固定件合成质心保持 y=0。

本地 CPE 理想足踝继续采用 14 mm Roll-first 和 Yaw 锁定，按实际轴点将足部扳手回传一次。上部保持 G1／G2 角参数及装配分支，数学窗为主动 ±50°、θ=90°±10°。足底采用 μ=0.45 八面内接摩擦锥、5 mm 留边和 5 mm 有限承压网格，主工况格顶压力 100 kPa。卸载时轮组均离地，单足端点承载侧竖直 147.15 N、对侧三分力零。独立虚功差分和镜像坐标残差随证据保存。候选初值按相同顺序和次数上限配给。

{link('原尺寸及中心回归','回归及闭环关口.json')} · {link('全精度尺寸、轮心、质量与一阶矩','九点全精度尺寸轮心及质量账.csv')} · {link('双侧压力剖分与力矩','正式双侧见证与同帧裕量.csv')} · {link('轮心、镜像与闭环','镜像与闭环残差.csv')}

## 二、九点和十二条邻边

"""
    for event in EVENTS:
        out+=f"### {EV_NAME[event]}\n\n| OC \\ PE | −2% | −3% | −4% |\n|---|---:|---:|---:|\n"
        for a in LEVELS:
            pieces=[pts[f"O{a}P{b}"][event] for b in LEVELS]
            out+=f"| −{a}% | "+" | ".join(fmt(z["worse"])+(" ✓" if z["formal_both"] else "") for z in pieces)+" |\n"
        textunit="N" if event=="remaining" else "N·m"
        boundary=[a for a in edges if a["event"]==event and a["end_at_minus4"]]
        out+=f"\n单位 {textunit}。✓ 代表该事件两侧均取得正式见证。向 −4% 的六条边中，**{sum(z['end_minus_start'] is not None and z['end_minus_start']< -1e-7 for z in boundary)} 条继续改善**。\n\n"
    out+="−4% 边界各比较采用同一行或同一列的 −3% 到 −4% 变化。详表含双侧差、未获见证、改善仍超额、仅一端过门槛和两端通过。局部点位的通过不覆盖边内连续尺寸。\n\n"
    out+=f"{link('十二条邻边分事件及较差侧差值','十二条相邻边分事件比较.csv')} · {link('九点热图','九点三工况热图.png')} · {link('九点正式验收','九点三事件正式验收表.csv')} · {link('双侧独立压力总账','独立双侧验收与汇总.json')}\n\n"
    out+="""## 三、代表点约束诊断

| 代表点 | 诊断及计算等级 | 余载 R／L（N） | 触地零载 R／L（N·m） | 离地 5 mm R／L（N·m） |
|---|---|---|---|---|
"""
    for key in reps["ids"]:
        wanted=[("fixed",r) for r in list(MODES)[:7]]+[("reselected",r) for r in ("pressure80","active49","joint21")]+[("joint_pose_single_factor",r) for r in ("pressure80","active49")]
        for stage,recipe in wanted:
            cases={x["event"]:x for x in diags if (x["id"],x["stage"],x["condition"])==(key,stage,recipe)}
            if not cases:continue
            vals=[]
            for event in EVENTS:
                z=cases.get(event,{})
                vals.append("／".join(fmt(z.get(k)) for k in ("value_R","value_L")))
            out+=f"| {key} | {recipe}（{ {'fixed':'定姿','reselected':'重选','joint_pose_single_factor':'联合合格姿态复配'}[stage] }） | {' | '.join(vals)} |\n"
    out+="""
pressure80 对所有有效格施加 80 kPa。初版诊断表曾把已换算的压力显示重复缩放。已按保存的单元实际法向力和几何面积还原，求解压力上限及见证没有变化。active49 预留主动角 1°，超出时列出轴号和缺角。pitch21／16／12／8 依次限制双脚实际净保持 Pitch，Roll 由平衡反求。joint21 同时施加 80 kPa、49°、Pitch 21 N·m。零载表列该诊断下实际腿轴峰值，与 11.16 N·m 的差额见逐案表。— 的具体原因见状态列，可能是固定姿态被排除、同约束压力 LP 无证据、重选失败或该档未执行。

"""
    js=[r for r in diags if (r["id"],r["condition"],r["stage"])==(lead,"joint21","reselected")]
    for t in js:
        unit="N" if t["event"]=="remaining" else "N·m"
        out+=f"{name(lead)} 联合重选的{EV_NAME[t['event']]}事件，R／L 为 **{fmt(t['value_R'])}／{fmt(t['value_L'])} {unit}**。\n\n"
    out+=f"{link('代表点及同帧初值登记','代表点及诊断初值登记.json')} · {link('诊断压力、力矩、角窗与失败','诊断轴矩压力与角窗矩阵.csv')} · {link('诊断未覆盖','诊断未覆盖工况.csv')} · {link('联合姿态的单因素独立复配','联合姿态的单因素复配.json')} · {link('压力显示复核','压力展示口径复核.json')}\n\n"
    out+="""## 四、450 mm 四轮端点与脚掌收纳

| 代表点 | 足板状态 | 四轮配载 | 左／右净空（mm） | 板轮采样值／保守下界（mm） | 足踝 Pitch／相对水平变化（°） |
|---|---|---|---|---|---|
"""
    for f in wh:
        state=("水平" if f["kind"]=="horizontal_plate" else str(f["grade_mm"])+" mm")
        value=lambda v:"／".join(fmt(x) for x in np.atleast_1d(v)) if v is not None else "—"
        out+=f"| {f['id']} | {state} | {'通过' if f['verified_equilibrium'] else f['status']} | {value(f['foot_gap_mm'])} | {fmt(f['wheel_proxy_signed_mm'])}／{fmt(f['conservative_mm'])} | {value(f['pitch'])}／{value(f['delta_pitch'])} |\n"
    out+=f"""
中心归档水平板代理碰撞和两级 Pitch 复现状态为 **{'一致' if read('组合1轮式归档复核.json')['matched'] else '有差异'}**。每只辅轮以至少 10 N 配载，主轮力矩 ±4 N·m。取 −100°～+100° 范围内按 2° 采样的最小绝对达标角，再对该姿态复算四轮载荷。足踝保持、止挡、转轴极限及连续扫掠仍待实体依据。正净距为指定足板和轮外包络的数值结果。

{link('轮式净空与首个采样角','450轮式端点及收纳矩阵.csv')} · {link('四轮静力和接触证书','450轮式收纳与四轮见证.jsonl')} · {link('全角度采样','轮式Pitch等步距扫描.jsonl')}

## 五、预算与停点

本专项使用 **{len(bill)}／800** 次求解，第六轮累计 **{OLD+len(bill):,}／24,000** 次。各包分摊为 { '、'.join(f'{x} {v}' for x,v in summary['package_counts'].items()) }。搜索边界止于 −4%，边界方向及代价供联合审核。连续卸载、足轮切换与实体执行性留待各自验收。现提交三方审核。

{link('验收与追溯','验收与追溯.json')} · {link('分包和逐次调用账','合并调用账.jsonl')} · {link('失败姿态索引','失败姿态及停止原因.csv')} · {link('复现说明','复现说明.md')} · {link('文件指纹','结项文件_SHA256.json')}
"""
    (HERE/TITLE).write_text(out,encoding="utf8")


def main():
    reg=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(k))==v for k,v in reg["sha"].items())
    assert all(n.digest(PRE/k)==v for k,v in n.read_json(PRE/"结项文件_SHA256.json").items())
    assert read("回归及闭环关口.json")["ok"]
    pts=mapping(); assert len(pts)==9
    eg=grid_edges(pts)
    d1,out,ds=compile_grid(reg,pts)
    reps=read("代表点及诊断初值登记.json")["ids"]
    dtab=diagnostic_table(lines("代表点诊断逐案.jsonl")+read("联合姿态的单因素复配.json"),reps)
    wh=wheel_table(lines("450轮式收纳与四轮见证.jsonl"))
    raw=lines("九点双侧逐案.jsonl")
    assert len(raw)==180
    tab("失败姿态及停止原因.csv",[dict(id=q["name"],event=q["event"],trial=q["trial"],side=q["support"],
       status=q["record"]["status"],outer=q["outer"],pose=q["pose"],geometry=q["record"].get("geometry"))
       for q in raw if not q["record"]["accepted"]])
    figure(pts)
    bill=history();count=Counter(q["package"] for q in bill)
    assert len(bill)<=800 and all(count[k]<=v for k,v in LIMITS.items())
    points=Counter(z["point"] for z in bill if z["package"]=="screen")
    assert len(points)==9 and max(points.values())<=40
    for p in {z["file"] for z in bill}:assert [z["call"] for z in bill if z["file"]==p]==list(range(1,1+sum(q["file"]==p for q in bill)))
    for i,row in enumerate(bill,1):append("合并调用账.jsonl",dict(specialty_call=i,R6_cumulative=OLD+i,**row))
    r=dict(calls=len(bill),cumulative=OLD+len(bill),package_counts=dict(count),
           package_limits=LIMITS,per_point_screen=points,proposal_three_party_review=True,
           endpoint_formal={e:[id for id,q in pts.items() if q[e]["formal_both"]] for e in EVENTS},
           edges_formal={e:[(r["start"],r["end"]) for r in eg if r["event"]==e and r["label"]=="both_formal"] for e in EVENTS},
           independent_witness_count=len(ds),grid_configuration_count=len(d1),data_row_count=len(out),
           verified_input_hashes=reg["sha"],runtime={k:version(k) for k in ("scipy","numpy","matplotlib")},
           native_CAD_touched=False,promoted=0,scope="bounded endpoint numerical and proxy evidence")
    store("验收与追溯.json",r)
    (HERE/"复现说明.md").write_text("""# 复现说明

在方案 B 下的新目录保留前序只读归档，使用 Python UTF-8 模式，将 OPENBLAS_NUM_THREADS 和 OMP_NUM_THREADS 都设为 1。运行 import grid_core as g; g.register(); g.replay()。依次运行 grid_screen.py screen、grid_screen.py verify、grid_screen.py select、grid_diag.py、grid_diag_cross.py、grid_pressure_display.py、grid_wheel.py、grid_report.py。审计复现可保留原逐案和调用日志，只运行只读汇总入口。

搜索模型沿用前序物理与数值口径。主路径使用 5 mm 单元的有限压力，诊断中的单足姿态外层以法向压力多面体和准静态合力产生候选，再按完整接触分解重验。轮式保持角是有限采样与理想保持条件。调用上限或中断状态按日志记载。
""",encoding="utf8")
    write_report(reg,pts,eg,dtab,wh,bill,ds,r)
    manifest={p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"}
    store("结项文件_SHA256.json",manifest)
    print("report",len(bill),dict(count),r["endpoint_formal"],flush=True)


if __name__=="__main__":main()

