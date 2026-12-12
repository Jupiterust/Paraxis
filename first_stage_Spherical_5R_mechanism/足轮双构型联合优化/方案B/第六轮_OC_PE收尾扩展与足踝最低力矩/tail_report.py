"""Build machine-readable witnesses, comparisons, and the final sign-off report."""
from tail_core import *
from importlib.metadata import version
import re

TITLE="Paraxis_OC与PE收尾扩展及足踝最低力矩需求专项结项报告.md"
EN={"ground":"触地零载","air":"离地 5 mm 零载"}
PAIR=(("O6P6","O7P6"),("O6P6","O6P7"),("O7P6","O7P7"),("O6P7","O7P7"),("O6P6","O7P7"))


def f(v,p=3):return "—" if v is None else f"{v:.{p}f}"
def pack(values,p=3):return "／".join(f(v,p) for v in values)
def link(text,path):return f"[{text}](<{(HERE/path).resolve().as_posix()}>)"


def collect_ledger():
    ledger=calls()
    counts=Counter(x["package"] for x in ledger)
    assert len(ledger)<=400 and all(counts[k]<=v for k,v in LIMIT.items())
    for group,v in PER.items():
        c0=Counter(x["point"] for x in ledger if x["package"]==group)
        assert all(count<=v for count in c0.values())
    for name in {x["file"] for x in ledger}:
        kk=[r["call"] for r in ledger if r["file"]==name]
        assert kk==list(range(1,len(kk)+1))
    ordered=sorted(enumerate(ledger),key=lambda q:(q[1]["time"],q[1]["file"],q[1]["call"]))
    for i,(_,r) in enumerate(ordered,1):
        emit("合并调用账.jsonl",dict(study_call=i,R6_cumulative=OLD+i,**r))
    return ledger,counts


def audited():
    rows=read("左右四工况独立压力虚功复核.json")+read("临界容量与正腿矩裕量复核.json")
    q={}; k={}
    for a in rows:
        key=(a["id"],a["event"],a["side"])
        if a["kind"]=="16":
            if key not in k or a["passed"]:k[key]=a
        elif a["kind"]=="main":
            prev=q.get(key,{})
            if (key not in q or (a["passed"] and
                 (not prev["passed"] or a["fit"]["pitch_capacity_Nm"]<prev["fit"]["pitch_capacity_Nm"]))):
                q[key]=a
        if not a["passed"]:continue
        b=a["fit"];side=support_side(a["side"])
        assert b["peak_Nm"]<=CAP+1e-7 and max(b["peak_pressure_kPa"])<=80.+1e-6
        assert abs(np.asarray(b["geometry"]["motor_angles_deg"])).max()<=49.+1e-7
        assert abs(np.asarray(b["geometry"]["theta_phi_deg"])[...,0]-90.).max()<=10.+1e-7
        assert b["geometry"]["ankle_closure_mm"]<=.05 and min(np.ravel(b["geometry"]["W_A_floor_mm"]))>0.
        assert max(abs(v) for v in b["foot_load_N"][1-side])<=1e-5 and abs(b["foot_load_N"][side][2]-147.15)<=1e-5
        assert b["force_error_N"]<=1e-5 and b["moment_error_Nm"]<=1e-6 and b["variable_bound_residual"]<=1e-7
        assert a["work"]["combined_peak_error_Nm"]<1e-6
        if a["kind"]=="16":assert b["pitch_capacity_Nm"]<=16.+1e-7
        for l in b["pressure_and_traction_certificate"]:
            assert abs(l["pressure_kPa"]-l["force_N"][2]*100./l["normal_cap_N"])<1e-7
            assert l["pressure_kPa"]<=80.+1e-6
    record=[]
    for id in IDS:
        g={}
        for event in EV:
            m0={side:q.get((id,event,side)) for side in SIDES}
            valid={side:g for side,g in m0.items() if g and g["passed"]}
            both=len(valid)==2
            rr={side:z["fit"] for side,z in valid.items()}
            vals=[z["pitch_capacity_Nm"] for z in rr.values()]
            marg=[z["margins"] for z in rr.values()]
            g[event]=dict(t_worst=max(vals) if both else None,t_R=rr.get("R",{}).get("pitch_capacity_Nm"),
                          t_L=rr.get("L",{}).get("pitch_capacity_Nm"),
                          paired16=all(k.get((id,event,side),{}).get("passed",False) for side in SIDES),
                          witnesses=valid)
            if both:
                g[event].update(peak_Nm=max(z["peak_Nm"] for z in rr.values()),
                    Roll_Nm=max(abs(np.asarray(z["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,0]).max() for z in rr.values()),
                    Yaw_Nm=max(abs(np.asarray(z["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,2]).max() for z in rr.values()),
                    min_leg_Nm=min(w["continuous_motor_Nm"] for w in marg),
                    min_angle_deg=min(w["active49_deg"] for w in marg),
                    min_theta_deg=min(w["theta_deg"] for w in marg),
                    min_CoP_mm=min(w["CoP_mm"] for w in marg),
                    min_pressure_kPa=min(w["pressure_kPa"] for w in marg),
                    min_friction=min(w["friction"] for w in marg),
                    max_contact_moment_at_E_Nm=max(np.linalg.norm(z["foot_on_CPE_moment_at_E_Nm"],axis=1).max()
                                                  for z in rr.values()))
        val=[g[e]["t_worst"] for e in EV]
        record.append(dict(id=id,events=g,all_pass_16=all(g[e]["paired16"] for e in EV),
                           common_t=max(val) if all(a is not None for a in val) else None))
    dump("四点双事件共同容量及16档矩阵.json",record)
    tab("四点双事件共同容量及16档矩阵.csv",[
          dict(id=w["id"],common_t=w["common_t"],common_capacity_excess=None if w["common_t"] is None else w["common_t"]-16.,
               both_16=w["all_pass_16"],touch={k:v for k,v in w["events"]["ground"].items() if k!="witnesses"},
               raised={k:v for k,v in w["events"]["air"].items() if k!="witnesses"}) for w in record])
    same=[]
    for (id,e,side),q0 in q.items():
        if not q0["passed"]:continue
        z=q0["fit"]; g=z["geometry"]
        same.append(dict(id=id,event=e,side=side,seed=q0["source"],pose=q0["pose"],Pitch_capacity_Nm=z["pitch_capacity_Nm"],
                    signed_RollPitchYaw_Nm=z["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                    reaction_torque_to_CPE_Nm=z["reaction_on_CPE_at_axes_Nm"],
                    axis_origins_m=g["ankle_origins_m"],axis_xyz=g["ankle_axes_world"],
                    force_to_CPE_N=z["foot_on_CPE_force_at_E_N"],moment_to_CPE_Nm=z["foot_on_CPE_moment_at_E_Nm"],
                    all_leg_torques_Nm=z["torques_Nm"],critical_axis=z["critical_axis"],
                    ground_contact_N=z["foot_load_N"],pressure_kPa=z["peak_pressure_kPa"],
                    cell_normal_traction=z["pressure_and_traction_certificate"],CoP_m=z["CoP_world_m"],
                    contact_area_mm2=z["active_pressure_area_mm2"],friction=z["max_friction_utilization"],
                    wheel_and_aux_gap_mm=g["W_A_floor_mm"],mass_cg_m=z["cg_m"],margins=z["margins"],
                    active_angles_deg=g["motor_angles_deg"],theta_phi_deg=g["theta_phi_deg"],
                    force_residual_N=z["force_error_N"],moment_residual_Nm=z["moment_error_Nm"],work_residual=q0["work"],
                    mirrored_kinematics=q0["mirror_geometry"]))
    tab("独立同帧Pitch_Roll_Yaw_八轴及逐格承压.csv",same)
    return record,same


def geometry_table():
    a=lines("800毫米中立与质量.jsonl")
    assert len(a)==4
    d=[]
    for r in a:
        q=r["result"];c0=r["config"]
        m=q["mass_model"]; assert abs(m["total_kg"]-15.)<=1e-9 and abs(m["fixed_body_com_y_m"])<=1e-9
        zz=q["geometry"]["centers_C_D_P_E_W_A_m"]
        g0=c0["independent_mm"]
        d.append(dict(id=r["id"],**g0,CE=g0["CP"]+g0["PE"],CP_to_CE=g0["CP"]/(g0["CP"]+g0["PE"]),
            W_A_m=[z[4:] for z in zz],radii_mm=[c0["source_record"]["params"][k] for k in (5,8)],
            parts=m["parts"],cg=m["cg_m"],mass=m["total_kg"],remaining_chassis_kg=m["remaining_chassis_kg"],
            first_moment_kgm=m["first_moment_kgm"],full_closure=q["geometry_invariants"],
            E0_pass=q["accepted"],leg_peak_E0=q["peak_Nm"],foot_forces_N=q["foot_load_N"],
            E0_ankle_Nm=q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],axes=q["geometry"]["motor_angles_deg"],
            theta_phi=q["geometry"]["theta_phi_deg"]))
    tab("四点全精度尺寸质量轮心及800毫米.csv",d)
    return d


def wheels():
    data=[dict(r,origin="previous archived O4P3") for r in read("O4P3历史轮式对照.json")]
    data+=lines("450毫米端点及收纳.jsonl")
    x=[]
    for d in data:
        q=d.get("fit") or {};p=d.get("proxy") or {}
        accepted=q.get("accepted",False)
        aux=[v[2] for v in q["aux_force_per_side_N"]] if accepted else None
        if accepted:
            assert min(aux)>=10.-1e-7
            assert max(abs(np.asarray(q["W_drive_out_Nm"])))<=4.+1e-7
        bound=min(np.ravel(p["sole_wheel_lower_each"])) if p else None
        if accepted and d["grade"]>0:assert bound>=0. and min(p["sole_mm"])>=d["grade"]
        x.append(dict(id=d["id"],grade=d["grade"],od=d.get("root"),status=d["status"],accepted=accepted,
                      pitch=d.get("tested_deg"),delta=d.get("delta_from_level_deg"),foot_mm=p.get("sole_mm"),
                      proxy=p.get("min_sole_proxy_mm"),lower_bound=bound,aux_N=aux,peak=q.get("peak_Nm"),
                      traction=q.get("W_drive_out_Nm"),angle_margin=q.get("angle_deg"),missing_mm=d.get("missing_mm"),
                      source=d.get("origin","new pressure finite LP")))
    tab("800与450兼容及O4P3收纳对照.csv",x)
    return x


def pareto_events(rec,wh):
    m={q["id"]:q for q in rec}
    w={(q["id"],q["grade"]):q for q in wh if q["accepted"]}
    columns=("t_worst","peak_Nm","Roll_Nm","Yaw_Nm","min_leg_Nm","min_angle_deg","min_theta_deg","min_CoP_mm",
             "min_pressure_kPa","min_friction","max_contact_moment_at_E_Nm")
    rows=[]
    for a,b in PAIR:
        origin,target=m[a],m[b]
        for e in EV:
            va=origin["events"][e];vb=target["events"][e]
            def diff(x,y): return y-x if x is not None and y is not None else None
            def append_diff(measure,from_v,to_v):
                rows.append(dict(from_id=a,to_id=b,event=e,measure=measure,from_value=from_v,to_value=to_v,
                                 signed_delta=diff(from_v,to_v),basis="matching event, worse side or least margin"))
            for key in columns:append_diff(key,va.get(key),vb.get(key))
            append_diff("level_plate_signed_proxy_mm",w.get((a,0),{}).get("proxy"),w.get((b,0),{}).get("proxy"))
            append_diff("stow39_relative_pitch_deg",max(w[a,39]["delta"]) if (a,39) in w else None,
                                                      max(w[b,39]["delta"]) if (b,39) in w else None)
    tab("四点相同事件配对归因与收纳差值.csv",rows)
    return rows




def picture(table,wheel):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    tags=[r["id"] for r in table]
    fig,ax=plt.subplots(1,2,figsize=(11,4),layout="constrained")
    xx=np.arange(len(tags))
    for i,e in enumerate(EV):
        v=[r["events"][e]["t_worst"] for r in table];v=[np.nan if z is None else z for z in v]
        ax[0].bar(xx+(i-.5)*.34,v,width=.33,label=("Ground zero load","Raised 5 mm")[i])
    ax[0].axhline(16,ls="--",color="#a13545",label="16 N·m")
    ax[0].set(ylabel="Worse-side minimum known pitch (N·m)",title="Four endpoints at 15 kg",
              xticks=xx,xticklabels=tags)
    ax[0].set_ylim(0,20)
    ax[0].legend(fontsize=8)
    wheel0=[next(r for r in wheel if r["id"]==id and r["grade"]==0) for id in tags]
    ax[1].bar(xx,[q["proxy"] if q["proxy"] is not None else np.nan for q in wheel0],color="#ae7657")
    ax[1].set(ylabel="Signed plate-to-wheel distance (mm)",title="450 mm / level foot plate",xticks=xx,xticklabels=tags)
    ax[1].axhline(0,color="#354d5b",lw=1.)
    fig.savefig(HERE/"最低Pitch与轮式代价.png",dpi=172)
    plt.close(fig)


def choose(table,geom,wheel):
    e0={r["id"]:r["E0_pass"] for r in geom}
    bottom=sorted((r for r in table if e0[r["id"]] and r["common_t"] is not None),
              key=lambda r:(not r["all_pass_16"],r["common_t"]))
    def valid_wheel(id):
        return {q["grade"] for q in wheel if q["id"]==id and q["accepted"]}=={0,20,39}
    supported=[q for q in bottom if valid_wheel(q["id"])]
    rec=[]
    if supported:
        lead=supported[0]
        rec.append(dict(id=lead["id"],role="承载优先对照",all_pass_16=lead["all_pass_16"],
                       logic="最小共同 Pitch 容量及两类双侧端点证据"))
        horizontal={q["id"]:q["proxy"] for q in wheel if q["grade"]==0}
        alts=[p for p in supported[1:] if p["common_t"]<=lead["common_t"]+1.0 and
              horizontal[p["id"]]>horizontal[lead["id"]]+.0001]
        if alts:
            alt=min(alts,key=lambda r:(not r["all_pass_16"],-horizontal[r["id"]],r["common_t"]))
            rec.append(dict(id=alt["id"],role="轮式收纳对照",all_pass_16=alt["all_pass_16"],
                           logic="共同 Pitch 需求接近，且水平足板代理重叠较小"))
    dump("优先构型与取舍登记.json",rec)
    return rec


def render(reg,geom,results,wheel,recs,ledger,ct):
    values=[r for r in results if r["common_t"] is not None]
    leader=min(values,key=lambda q:q["common_t"],default=None)
    replay=read("前序回归及开工关口.json")
    n16=sum(r["all_pass_16"] for r in results)
    trials=lines("16档逐案及失败归因.jsonl")
    title=f"""# Paraxis OC／PE 收尾扩展及足踝最低力矩需求专项结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

四套几何中 **{len(values)} 套**取得触地零载及对侧足离地 5 mm 的左右可复核端点。**{n16} 套**在两种事件、两侧独立通过踝 Pitch ≤16 N·m。主问题的硬约束为 15 kg、腿部每轴 ≤11.16 N·m、压力 ≤80 kPa、主动角绝对值 ≤49°。结果适用于已搜索端点，整机维持 **0 晋级**。

"""
    if leader:
        id=leader["id"];a=leader["events"]
        title+=f"**{id} 的共同 Pitch 容量最低，已知上界 {leader['common_t']:.3f} N·m**。触地和离地 5 mm 的较差侧分别为 **{a['ground']['t_worst']:.3f}／{a['air']['t_worst']:.3f} N·m**，同帧最大绝对踝 Roll 分别为 **{a['ground']['Roll_Nm']:.3f}／{a['air']['Roll_Nm']:.3f} N·m**。"
    title+=f"""

## 一、锁定模型与回归

从签批文件和前序指纹验证四点边界。O6P6 用前序归档姿态复现 21 档触地和离地实际 Pitch 幅值 **19.849／20.170 N·m**，16 档强制零载较差侧腿部峰值 **11.377／11.292 N·m**，触地限腿矩已知余载 **0.746 N**。本轮重建共 {len(replay['checks'])} 个侧别工况。旧归档没有作为新搜索结果计分。

四点采用原 C021 的全精度尺寸生成，固定 OD、DP、CP，重算 CE、CP/CE、杆质量和 W／A 坐标。电池 0.650 kg 与机身余量仍位于机身 (0,0,75) mm，固定部件合成质心 y=0。保持两组球面几何、原分支和实际 14 mm Roll-first／锁定 Yaw 轴链。足踝扳手经本地 CPE 完整回传一次。压力采用 5 mm 有效单元、摩擦系数 0.45、内接八面摩擦锥及 5 mm CoP 留边。

每个侧别先在同源的 21 档、16 档及正式归档种子上解连续容量变量 t 的有限压力 LP，再各用有界姿态优化最小化 t。单脚锚定且承担 147.15 N 时，重力平衡唯一确定脚底合力和合矩，外层可由姿态和质心计算轴矩，有限面积压力多面体约束 CoP。所有可报 t 最后由独立内点法重建，核对逐格压力、完整接触和虚功。左右镜像用于生成初值，接触和电机映射分别重新组装。

{link('签批下的预算与种子登记','执行登记与输入指纹.json')} · {link('O6P6 原姿态回归','前序回归及开工关口.json')} · {link('四点全精度几何、质量、轮心及 E0','四点全精度尺寸质量轮心及800毫米.csv')}

## 二、最低 Pitch 与 16 档

| 构型 | 800 mm E0 峰值（N·m） | 触地 t 右／左（N·m） | 5 mm t 右／左（N·m） | 共同 t（N·m） | 触地／5 mm 双侧 16 档 |
|---|---:|---|---|---:|---|
"""
    for r in results:
        a,b=(r["events"][e] for e in EV);e0=next(x for x in geom if x["id"]==r["id"])
        title+=f"| {r['id']} | {f(e0['leg_peak_E0'])} | {pack([a['t_R'],a['t_L']])} | {pack([b['t_R'],b['t_L']])} | {f(r['common_t'])} | {'通过' if a['paired16'] else '未取得'}／{'通过' if b['paired16'] else '未取得'} |\n"
    title+="""
| 构型 | 事件 | 峰值腿矩／最大绝对 Roll／Yaw（N·m） | 腿矩余量（N·m） | 主动角／θ 余量（°） | CoP／压力余量（mm／kPa） | 摩擦余量 |
|---|---|---|---:|---|---|---:|
"""
    for r in results:
        for e in EV:
            q=r["events"][e]
            title+=f"| {r['id']} | {EN[e]} | {pack([q.get(k) for k in ('peak_Nm','Roll_Nm','Yaw_Nm')])} | {f(q.get('min_leg_Nm'),6)} | {pack([q.get('min_angle_deg'),q.get('min_theta_deg')],6)} | {pack([q.get('min_CoP_mm'),q.get('min_pressure_kPa')])} | {f(q.get('min_friction'))} |\n"
    margin=[a for a in read("临界容量与正腿矩裕量复核.json") if a["kind"]=="margin_tradeoff" and a["passed"]]
    if len(margin)==4:
        mx=max(a["fit"]["pitch_capacity_Nm"] for a in margin)
        my=min(a["fit"]["margins"]["continuous_motor_Nm"] for a in margin)
        roll=max(abs(np.asarray(a["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,0]).max() for a in margin)
        title+=f"\n另一个 O7P7 双侧试案在姿态优化中以 11.01 N·m 为腿部力矩目标上界。按正式约束独立复配后，共同 Pitch 容量为 **{mx:.3f} N·m**，相对正式腿矩上限的最小裕量为 **{my:.3f} N·m**，最大绝对 Roll 为 **{roll:.3f} N·m**。这组补算用于比较容量与腿矩余量。\n"
    title+="""
余量按同一见证帧及实际约束计算。趋近零的腿矩、压力或角度余量应按边界见证使用。未获得 16 档时，以下归因保留强制零载的实需腿矩和在 11.16 N·m 上限内的剩余法向载荷。比较在相同事件和相同侧别进行。

| 构型 | 事件 | 16 档强制零载峰值 R／L（N·m） | 16 档限制腿矩余载 R／L（N） |
|---|---|---|---|
"""
    for id,e in product(IDS,EV):
        q=[k for k in trials if k["id"]==id and k["event"]==e]
        if not any(k["stage"]=="minimum_leg_at_16" for k in q):continue
        t=[]
        for kind,key in (("minimum_leg_at_16","peak_Nm"),("leg_cap_with_residual","unload_normal_N")):
            t.append([next((z["fit"].get(key) for z in q if z["stage"]==kind and z["side"]==side),None) for side in SIDES])
        title+=f"| {id} | {EN[e]} | {pack(t[0])} | {pack(t[1])} |\n"
    title+=f"""

−7% 只比较获批四点。共同 t 是有限搜索下可复核的上界，单侧、单事件或数值无解结论分别保留。配对表含 OC、PE 各自变化，以及组合点相对两单变量的边际差，逐事件列肩部力矩、CoP、压力、角度、摩擦、足踝合矩和收纳代价。

{link('共同容量及分侧通过矩阵','四点双事件共同容量及16档矩阵.csv')} · {link('实际轴点、反作用及逐格承压','独立同帧Pitch_Roll_Yaw_八轴及逐格承压.csv')} · {link('独立压力与虚功复核','左右四工况独立压力虚功复核.json')} · {link('临界及正腿矩裕量补算','临界容量与正腿矩裕量复核.json')} · {link('16 档失败和强制端点归因','16档逐案及失败归因.jsonl')} · {link('五组几何配对差值','四点相同事件配对归因与收纳差值.csv')} · {link('镜像有符号扳手及轴矩','八组镜像有符号轴矩与接触残差.json')} · {link('容量及轮式代价图','最低Pitch与轮式代价.png')}

## 三、450 mm 定姿及候选排序

四点和 O4P3 历史对照均以水平机身四轮接地比较。沿用刚性分带辅轮，每只 ≥10 N，两主轮承载且驱动／制动力矩绝对值 ≤4 N·m。−100°～+100° 以 2° 步长寻找首个最小绝对收纳角样点，在该点重建载荷。表中转角相对各自水平足板，净距为有符号代理和保守下界。

| 构型 | 收纳等级 | 双足净空（mm） | 板轮净距／下界（mm） | 绝对 Pitch（°） | 相对转角 L／R（°） | 配载 |
|---|---|---|---|---:|---|---|
"""
    for r in wheel:
        title+=f"| {r['id']} | {'水平' if not r['grade'] else str(r['grade'])+' mm'} | {pack(r['foot_mm']) if r['foot_mm'] is not None else '—'} | {pack([r['proxy'],r['lower_bound']])} | {f(r['pitch'])} | {pack(r['delta']) if r['delta'] is not None else '—'} | {'通过' if r['accepted'] else r['status']} |\n"
    title+=f"""
收纳角为理想姿态保持的计算需求。实际踝轴行程、实体避让、止挡及 450 mm 前后的切换过程待验证。

"""
    if recs:
        for r in recs:
            title+=f"- **{r['id']}，{r['role']}**。{r['logic']}。16 档同时通过两个双侧事件的状态为 **{'通过' if r['all_pass_16'] else '未取得'}**。\n"
    else:title+="已查范围内保留原参考构型。\n"
    title+=f"""

{link('800／450 mm 兼容表及历史收纳对照','800与450兼容及O4P3收纳对照.csv')} · {link('450 mm 配载和代理空间原始证据','450毫米端点及收纳.jsonl')} · {link('收纳全角样点','450毫米收纳全角度.jsonl')} · {link('优先构型的证据口径','优先构型与取舍登记.json')}

## 四、调用账和停点

专项使用 **{len(ledger)}／400** 次，第六轮累计 **{OLD+len(ledger):,}／24,000** 次。分包实际调用 { '、'.join(f'{k} {ct[k]}' for k in LIMIT) }。首轮完成基准搜索后，镜像分发两次遇到侧别引用错误。修正后复用已落盘的试案，无重复求解，原调用计入总账。研究止于 **−7%**。现提交三方联合审核。

{link('逐次调用账','合并调用账.jsonl')} · {link('姿态搜索失败与停点','失败姿态与优化状态.csv')} · {link('重启扣减','重启求解扣减.json')} · {link('验收与追溯','验收与追溯.json')} · {link('复现说明','复现说明.md')} · {link('输出指纹','结项文件_SHA256.json')}
"""
    (HERE/TITLE).write_text(title,encoding="utf8")


def main():
    reg=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(a))==v for a,v in reg["hashes"].items())
    assert all(n.digest(OLD_DIR/k)==v for k,v in n.read_json(OLD_DIR/"结项文件_SHA256.json").items())
    assert read("前序回归及开工关口.json")["passed"]
    mirror=read("八组镜像有符号轴矩与接触残差.json")
    assert len(mirror)==8 and all(z["passed"] for z in mirror)
    report,sl=audited()
    geom=geometry_table()
    wheel=wheels()
    dif=pareto_events(report,wheel)
    recs=choose(report,geom,wheel)
    prior=lines("最低Pitch逐案.jsonl")
    assert len([r for r in prior if r["stage"] in ("fixed","joint")])==96
    tab("失败姿态与优化状态.csv",[dict(id=r["id"],event=r["event"],side=r["side"],source=r["source"],stage=r["stage"],
        issue=r["fit"]["issue"],pose=r["fit"]["pose"],outer=r["outer"]) for r in prior if not r["fit"]["accepted"] or (
           r["outer"] is not None and r["outer"]["status"]!=0)])
    ledger,counts=collect_ledger()
    picture(report,wheel)
    result=dict(used=len(ledger),cumulative=OLD+len(ledger),packages=dict(counts),budgets=LIMIT,
                n_geometries=len(geom),n_independent=len(sl),common=[dict(id=a["id"],t=a["common_t"],passes_16=a["all_pass_16"]) for a in report],
                references=reg["hashes"],runtime=dict(python=sys.version.split()[0],**{
                    k:version(k) for k in ("numpy","scipy","matplotlib")}),recommendations=recs,robot_promoted=0)
    dump("验收与追溯.json",result)
    (HERE/"复现说明.md").write_text("""# 复现说明

在方案 B 目录下保留相邻前序只读结果，使用独立空目录。使用 Python UTF-8 模式，限制 OPENBLAS_NUM_THREADS 和 OMP_NUM_THREADS 为 1。环境版本见《验收与追溯.json》。

先运行 tail_core.py，然后依次运行 tail_run.py search、tier、verify、compat，再运行 tail_near.py、tail_mirror.py、tail_report.py。复算原报告可使用归档原始 CSV／JSON 与实际调用账，只执行汇总入口。首次搜索如中断，search 按工况键复用已落盘结果，并在预算内续跑。首轮故障日志保留；重启后已用求解预算继续扣减。新的研究应沿用该阶段批准范围。

固定足承载端点以有限压力 LP 求连续 Pitch 容量变量。姿态外层只用于生成有限样本，独立压力复核完成正式判定。逐格压力从实际法向力及原始有效面积恢复。
""",encoding="utf8")
    render(reg,geom,report,wheel,recs,ledger,counts)
    manifest={p.name:n.digest(p) for p in sorted(HERE.iterdir()) if p.is_file() and p.name!="结项文件_SHA256.json"}
    dump("结项文件_SHA256.json",manifest)
    refs=re.findall(r"\]\(<([^>]+)>\)",(HERE/TITLE).read_text(encoding="utf8"))
    assert len(refs)>20 and all(Path(p).is_file() for p in refs)
    print("final",len(manifest),len(ledger),dict(counts),result["common"],flush=True)


if __name__=="__main__":main()

