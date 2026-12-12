"""Read-only evidence packaging and joint feasible-domain synopsis."""
from collections import defaultdict
from importlib.metadata import version
from itertools import product
from joint_core import *
from joint_verify import candidates,collect,objective_keys

REPORT="Paraxis_腿部与足踝联合力矩可行域专项结项报告.md"


def link(label,path):
    return f"[{label}](<{(HERE/path).resolve().as_posix()}>)"


def number(x,prec=3):
    return "—" if x is None else f"{x:.{prec}f}"


def key3(value):
    return tuple(value[k] for k in ("leg_cap","roll_cap","pitch_cap"))


def dedup(items,fn):
    keep={}
    for x in items:keep.setdefault(fn(x),x)
    return list(keep.values())


def pareto(incoming):
    pools=defaultdict(list)
    for x in incoming:
        v=x["result"]
        left=v["foot_load_N"][0][2]
        event="E0" if x["mode"]=="E0" else ("raised_E1" if x["lift"] else
              ("touch_E1" if left<=1e-5 else "partial_bilateral"))
        q=objective_keys(x)
        pools[x["total"],event].append((q,x,event))
    winners=[]
    for group,ss in pools.items():
        ss=dedup(ss,lambda pair:tuple(round(x,6) for x in pair[0]))
        points=np.asarray([z[0] for z in ss])
        tol=1e-6
        for i,(q,r,event) in enumerate(ss):
            keep=not any(np.all(points<=points[i]+tol,axis=1)&np.any(points<points[i]-tol,axis=1))
            if not keep:continue
            x=r["result"]
            winners.append(dict(mass_kg=r["total"],event=event,source=r["origin"],trial=r["id"],
                      leg_cap=r["leg_cap"],ankle_caps=r["axes"],pose=r["pose"],
                      left_N=max(0.,float(q[0])),peak_Nm=q[1],pitch_abs_Nm=q[2],roll_abs_Nm=q[3],
                      CoP_mm=-q[4],pressure_kPa=-q[5],active_deg=-q[6],theta_deg=-q[7],
                      friction_margin=-q[8],axis=x["critical_axis"],
                      signed_ankle_Nm=x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],leg_torques_Nm=x["torques_Nm"],
                      signed_margins=x["margins"],model="ideal local CPE, finite sole pressure grid"))
    write_csv("Pareto_同质量同接触事件.csv",winners)
    return winners


def exact_ledgers():
    ledger=logs()
    count=Counter(x["package"] for x in ledger)
    for f in set(r["source"] for r in ledger):
        a=[x["call"] for x in ledger if x["source"]==f]
        assert a==list(range(1,len(a)+1))
    assert len(ledger)<=1800 and all(count[k]<=v for k,v in BOUNDS.items())
    for i,row in enumerate(ledger,1):
        append("合并调用账.jsonl",dict(study_call=i,R6_total=PREVIOUS+i,**row))
    return ledger,count


def coverage(all_data,ledger):
    records=[]
    detailed=[]
    for mass,(fixed,search) in all_data.items():
        counts=Counter(q["disposition"] for q in fixed)
        for case in ("E0","ground","air","partial"):
            tested={key3(q) for q in fixed if q["case"]==case}
            for cap,r,pitch in product(CAPS,ROLLS,PITCH):
                if (cap,r,pitch) not in tested:
                    detailed.append(dict(mass_kg=mass,disposition="not_covered",case=case,
                        leg_cap=cap,roll_cap=r,pitch_cap=pitch,why="lower-mass quota of representative pairs"))
            for q in fixed:
                if q["case"]==case:
                    detailed.append(dict(mass_kg=mass,**q))
        totals={}
        for q in search:
            totals[q["seed"]]=max(totals.get(q["seed"],0),q["cum_iters"])
        assert max(totals.values())<=120
        assert mass!=15. or len(totals)<=8
        records.append(dict(mass_kg=mass,fixed_solved=counts["solved"],fixed_pruned=counts["pruned"],
                  untested_capacity_cells=384-len(fixed),posture_refinements=len(search),
                  seeds=totals,admissible_fixed_success=sum(q.get("accepted",False) for q in fixed)))
    write_csv("固定姿态档位与覆盖.csv",detailed)
    faults=[dict(mass=mass,seed=q["seed"],i=q["i"],status=a["status"],leg_cap=a["leg_cap"],
             pose=q.get("optimized_pose"),caps=q["ankle_caps"],outer=q.get("outer_trace",{}).get("message"))
            for mass,(_,search) in all_data.items() for q in search for a in q.get("checks",[]) if not a.get("accepted")]
    write_csv("重选失败姿态索引.csv",faults)
    write_csv("调用包与搜索覆盖摘要.csv",records)
    return records


def suitability(entries,gate):
    summary=[]
    for spec in CONCEPTS:
        q=[x for x in entries if x["concept"]==spec["id"]]
        extras=[x for x in q if x.get("hardware")]
        span={}
        for mass,cap in ((15.,11.16),(15.,13.),(14.,11.16),(13.,11.16)):
            rr=[x for x in q if (x["total_kg"],x["leg_cap"])==(mass,cap)]
            tag=f"{mass:g}kg_{cap:g}Nm"
            e0=[x for x in rr if x["stage"]=="E0" and x["model_pass"]]
            e1=[x for x in rr if x["contact_zero_required"] and x["model_pass"]]
            pp=[x["foot_load_N"][0][2] for x in rr if x["stage"]=="partial" and x["model_pass"]]
            span[tag]=dict(E0_pass=bool(e0),E1_pass=bool(e1),
                           min_E1_leg_peak=min((x["peak_Nm"] for x in e1),default=None),
                           min_E1_pitch_abs=min((x["pitch_abs_required_Nm"] for x in e1),default=None),
                           min_E1_roll_abs=min((x["roll_abs_required_Nm"] for x in e1),default=None),
                           partial_left_N=min(pp,default=None),tested=len(rr))
        detail=dict(concept=spec["id"],family=spec["kind"],active=spec["active"],caps=spec["cap"],
              net_added_kg=2*sum(spec["parts"]),mass_evidence="budget hypothesis only",
              main_pair_independently_verified=spec["id"] in gate["paired_models_15kg_11p16"],
              available_mounting="local CPE / sole; projected 14 mm offset pivots; bracket shell not designed",
              proof="bounded physics model, nominal ankle capacities not measured")
        summary.append(dict(detail,**span))
    write_csv("四类足踝概念矩阵.csv",summary)
    dump("四类足踝概念矩阵.json",summary)
    return summary


def plot_summary(caps15,concepts,gates,par):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(12.5,4.7),layout="constrained")
    phases=((15.,11.16),(15.,12.),(15.,13.),(15.,14.),(14.,11.16),(13.,11.16))
    mass_labels=["15 kg\n11.16","15 kg\n12","15 kg\n13","15 kg\n14","14 kg\n11.16","13 kg\n11.16"]
    ymax=0.
    for i,(mass,cap) in enumerate(phases):
        q=next((x for x in gates if x.get("accepted") and "selection" in x and
                (x["selection"]["total"],x["selection"]["leg_cap"])==(mass,cap)
                and x["selection"]["event"]=="touch_or_loaded"),None)
        if q is None:continue
        val=float(q["result"]["foot_load_N"][0][2]); ymax=max(ymax,val)
        ax[0].bar(i,max(val,.025),color="#287577" if val<=1e-5 else "#446c9d")
        ax[0].text(i,max(val,.025)+.12,f"{val:.3f}",ha="center",size=9)
    ax[0].set(xticks=range(len(phases)),xticklabels=mass_labels,ylim=(0,max(ymax+.75,2)),
              ylabel="Minimum found left foot normal load (N)",title="Independently checked, touch or partial support")
    ax[0].grid(axis="y",alpha=.2)
    labels=["Ground zero / 15 kg","Lift 5 mm / 15 kg","Ground zero / 14 kg","Ground zero / 13 kg"]
    cols=((15.,"touch_E1"),(15.,"raised_E1"),(14.,"touch_E1"),(13.,"touch_E1"))
    for idx,(mass,event) in enumerate(cols):
        q=[x for x in par if (x["mass_kg"],x["event"])==(mass,event)]
        if q:
            ax[1].scatter([x["pitch_abs_Nm"] for x in q],[x["peak_Nm"] for x in q],
                        label=labels[idx],s=25,alpha=.8)
    ax[1].axhline(11.16,color="#953849",lw=1,ls="--",label="11.16 N·m")
    ax[1].set(xlabel="Required max absolute ankle pitch torque (N·m)",ylabel="Peak leg motor torque (N·m)",
              title="Pareto witnesses grouped by mass and contact")
    ax[1].grid(alpha=.18)
    ax[1].legend(fontsize=8)
    fig.savefig(HERE/"联合力矩与卸载边界.png",dpi=170)
    plt.close(fig)




def report(gate,spans,ledger,bills,par):
    base=read("阶段I回归与传力核对.json")
    checks=gate["checks"]
    trade=read("典型踝轴上限联合前沿独立复核.json")
    detail=read("概念诊断端点与被动轴残差.json")
    aa15=next(x for x in detail["dual_axis_independent"] if x["total_kg"]==15. and x["stage"]=="refined_ground")
    aa13=next(x for x in detail["dual_axis_independent"] if x["total_kg"]==13. and x["stage"]=="mass_refined")
    mismatch=next(z for z in detail["local_passive_fixed_comparison"] if z["concept"]=="AP2")

    def winner(ms,cap,e="touch_or_loaded"):
        return next((z["result"] for z in checks if z.get("accepted") and "selection" in z
           and (z["selection"]["total"],z["selection"]["leg_cap"],z["selection"]["event"])==(ms,cap,e)),None)

    air=winner(15.,13.,"raised")
    ground=winner(15.,13.)
    left=winner(15.,11.16)
    fd=max((z["virtual_work"]["combined_peak_error_Nm"] for z in checks if z.get("virtual_work")),default=0.)
    main_count=sum(z["15kg_11.16Nm"]["E0_pass"] for z in spans)
    out=f"""# Paraxis 腿部与足踝联合力矩可行域专项结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

固定 C021、15 kg 和原数学角窗。**八轴限制为 11.16 N·m 时，最小已知左足法向余载为 {left['foot_load_N'][0][2]:.3f} N。** 理想踝取得触地零载和左足离地 5 mm 的右足独立承载见证，两者仍超过 11.16 N·m。通过 15 kg 水平 E0 的足踝概念有 **{main_count}／8** 个，通过正式 E0 和 E1 独立复核的有 **{len(gate['paired_models_15kg_11p16'])}** 个。整机维持 **0 晋级**。

## 1. 基线及回传定义

| 工况 | 八轴峰值（N·m） | 左足法向力（N） |
|---|---:|---:|
"""
    for id,label in (("E0","800 mm 水平站姿"),("ground","触地零载归档点"),("air","左足离地 5 mm 归档点"),("partial","11.16 N·m 余载归档点")):
        z=base["replays"][id]["trial"]
        out+=f"| {label} | {z['peak_Nm']:.3f} | {z['foot_load_N'][0][2]:.3f} |\n"
    out+=f"""
同一模型复现了四个前序姿态。保持 C021 250／250 mm 全精度几何、原分支、主动 ±50°、θ=90°±10°，保留原近奇异判据和机身搜索范围。E0 四个 θ 均为 90°；E1 右足锚定、四轮离地且反力为零。接触采用 μ=0.45、CoP 留边 5 mm、5 mm 压力网格及 100 kPa 数值上限。

在 14 mm 偏置 Roll-first 足踝，将地面反力及足板自重组成 E 点扳手，移至三个实轴点后分别投影为 Roll、Pitch 与锁定 Yaw。向 CPE 回传等值反向的接触力和力矩，通过下部五杆与球面主动映射传到八轴。重力、接触力、力臂、轴点和力偶均随帧记录，完整扳手只计一次。独立电机虚功差分最大误差 **{fd:.2e} N·m**。概念新增质量的重力虚功也作了独立差分。

B2 仍按原 OC 传力和估算质量解释，历史左脚余载为 19.239 N，放开本地踝平衡后为 10.716 N。C2 同类对照为 57.353／49.306 N。前序超迭代所得 3.899 N 只在原审计记录中保留。

{link('基线与虚功证据','阶段I回归与传力核对.json')} · {link('逐轴反作用','端点反作用与八轴数据.csv')} · {link('前序拓扑归因','../第六轮_足踝机械拓扑有限筛选/卸载末帧同姿态约束归因.json')} · {link('前序迭代审计','../第六轮_单足承载理论可行域/初值迭代审计.json')}

## 2. 腿部、足踝与有限承压边界

| 整机质量（kg） | 腿部力矩上限（N·m） | 最低已知左足余载（N） | 同帧峰值（N·m） | 临界轴 | 较正式上限超额（N·m） |
|---:|---:|---:|---:|---|---:|
"""
    for ms,limits in ((15.,CAPS),(14.,(11.16,12.)),(13.,(11.16,))):
        for cap in limits:
            f=winner(ms,cap)
            if f is None:continue
            out+=f"| {ms:g} | {cap:g} | {f['foot_load_N'][0][2]:.3f} | {f['peak_Nm']:.3f} | {f['critical_axis']} | {f['official_over_Nm']:.3f} |\n"
    q=left["margins"];g=ground["margins"]
    out+=f"""
15 kg 触地零载见证的右脚承载 147.15 N，有符号 Roll／Pitch／Yaw 为 **{', '.join(number(x) for x in ground['ideal_on_foot_axis_Roll_Pitch_Yaw_Nm'][1])} N·m**。CoP 裕量 **{g['CoP_mm']:.3f} mm**，压力裕量 **{g['pressure_kPa']:.3f} kPa**，最小主动角裕量 **{g['active_deg']:.6f}°**。离地 5 mm 的最低见证为 **{air['peak_Nm']:.3f} N·m**，较上一轮离地见证改善 **{base['replays']['air']['archived_peak_Nm']-air['peak_Nm']:.3f} N·m**，来自有界姿态重选。

正式上限的 15 kg 余载点，CoP／压力／摩擦最小裕量分别为 **{q['CoP_mm']:.3f} mm／{q['pressure_kPa']:.3f} kPa／{q['friction']:.3f}**，右足 Pitch 保持力矩为 **{left['ideal_on_foot_axis_Roll_Pitch_Yaw_Nm'][1][1]:.3f} N·m**。在相同姿态、质量及传力模型下，收紧踝轴容量只会缩小可行域。

### 双轴容量的代表性取舍

| 接触 | Roll／Pitch 上限（N·m） | 八轴峰值（N·m） | 实际最大绝对 Roll／Pitch（N·m） | 临界轴 |
|---|---|---:|---|---|
"""
    for z in trade:
        f=z["result"]
        if not f.get("accepted"):continue
        a,b=z["ankle_caps"]
        label="离地 5 mm" if z["left_clearance_m"] else "触地零载"
        out+=f"| {label} | {a:g}／{b:g} | {f['peak_Nm']:.3f} | {f['roll_abs_required_Nm']:.3f}／{f['pitch_abs_required_Nm']:.3f} | {f['critical_axis']} |\n"
    out+=f"""
15 kg 的四个定姿覆盖 384 项。先求理想踝、再单轴扫描、最后双轴约束。仅在同姿态、质量、腿部上限和模型下，从已证不可行的宽容量向子集剪枝。14／13 kg 各保留 80 项代表档位，其他档位明确标注未覆盖。有符号联合样点的两脚轴矩取自同一个接触解。按相同质量、同接触事件和同等模型分组，保留 **{len(par)}** 条非支配数值见证。局部搜索结果无法给出全局不可行证明。

{link('逐档覆盖','固定姿态档位与覆盖.csv')} · {link('有符号联合样点','定姿有符号踝矩联合样点.jsonl')} · {link('双轴独立复核','典型踝轴上限联合前沿独立复核.json')} · {link('Pareto 表','Pareto_同质量同接触事件.csv')} · {link('对照图','联合力矩与卸载边界.png')}

## 3. 同参数镜像足踝概念

| 模型 | 轴配置 | 主工况 E0 | 主工况 E1 | 15 kg／13 N·m E1 | 13 kg／11.16 N·m E1 | 双侧新增估算（kg） |
|---|---|---|---|---|---|---:|
"""
    names={"passive":"全被动","active_pitch":"主动 Pitch＋被动 Roll","active_roll":"主动 Roll＋被动 Pitch","dual_active":"双主动"}
    for r in spans:
        main=r["15kg_11.16Nm"]; up=r["15kg_13Nm"]; reduced=r["13kg_11.16Nm"]
        def y(a):return "通过" if a else "未取得"
        out+=f"| {r['concept']} | {names[r['family']]} | {y(main['E0_pass'])} | {y(main['E1_pass'])} | {y(up['E1_pass'])} | {y(reduced['E1_pass'])} | {r['net_added_kg']:.3f} |\n"
    out+=f"""
每类登记两套参数。镜像局部坐标中 Roll 换号、Pitch 同号，共用中立位、预紧与刚度。第一套弹性参数来自已有 CPE 双轴预紧的镜像投影。第二套对共同有符号轴矩样点有界拟合。被动轴按 0.020 N·m 力矩残差逐轴核验。双主动用椭圆容量代理复查组合利用率，持续输出能力待实测。新增件按执行器、传动、弹性件、支座和紧固件分别记质量与质心，从剩余机身预算抵销后重算质心和重力。

AA2 双主动假设的容量为 Roll 5／Pitch 21 N·m。新增估算质量 **1.740 kg**。15 kg／13 N·m 诊断下，触地零载峰值 **{aa15['result']['peak_Nm']:.3f} N·m**，椭圆代理容量裕量 **{100*aa15['combined_axis_margin']:.2f}%**。13 kg／11.16 N·m 对照中，独立复核峰值 **{aa13['result']['peak_Nm']:.3f} N·m**，机身预算仅余 **{aa13['result']['hardware']['remaining_body_kg']:.3f} kg**。AP2 在 13 kg 重选端点、保持同姿态和部件质量并放开踝轴规律时可配载，加载侧需要的 Roll 与被动规律差 **{mismatch['signed_deficit_Nm'][1][0]:.3f} N·m**。该对照定位了被动 Roll 的同姿态缺口，也保留了独立重规划的可能性。

780 g 采用项目方报告的单台称量，八台按 6.24 kg 入账。归档简化外廓为 Ø106 × 40 mm，可从 CAD 回查输出安装面。现有资料未找到记录是否包含输出附件与紧固件的称量清单。原生占位质量与总成实测口径分开保留。14／13 kg 对照扣减剩余机身质量预算，同时保留八台电机、轮组、足板和杆件。真实减重来源、足踝实际轴座尺寸、实体扫掠及装配空间仍待确定。

持续保持能力需要在输出端记录正负力矩、转速、持续时间、电流、温升和散热安装条件。双主动还需同时间段的两轴组合试验。既有峰值及理想数学容量保留其各自的证据等级。

{link('概念矩阵','四类足踝概念矩阵.csv')} · {link('逐案轴矩和回传','四类足踝同参数验收逐案.jsonl')} · {link('镜像硬件参数','镜像被动轴参数.json')} · {link('概念诊断独立复核','概念诊断端点与被动轴残差.json')} · {link('质量与质心账','定姿质量分布.jsonl')} · {link('关节总成证据','电机关节总成证据与持续验证口径.json')}

## 4. 关口与调用账

8 个登记初值累计均在 120 步内。R0 首次优化结束后遇到姿态重建接口错误，重启前扣除了已用的 **56 步**，调用照常入账。固定姿态有符号扫描首次分发时出现目标类型错误，在求解前修复，未发出求解调用。闭环、角窗和压力失败与迭代止限见逐案记录。

**17／33 节点路径包未启动，使用 0 次。** 四类足踝缺少 15 kg／11.16 N·m 的同参数 E0＋E1 独立见证。13 kg 或腿部诊断容量的见证停在其各自端点。现提交三方联合审核。

专项 **{len(ledger):,}／1,800** 次，第六轮累计 **{PREVIOUS+len(ledger):,}／24,000** 次。分包实际用量为 { '、'.join(f'{k} {bills[k]}' for k in BOUNDS) }。已复核历史档案的文件指纹。

{link('独立复核与关口','独立复核与关口.json')} · {link('阶段 III 停点','阶段III停点.json')} · {link('调用账','合并调用账.jsonl')} · {link('覆盖和失败索引','调用包与搜索覆盖摘要.csv')} · {link('复现说明','复现说明.md')} · {link('结果文件哈希','结项文件_SHA256.json')}
"""
    (HERE/REPORT).write_text(out,encoding="utf-8")


def main():
    reg=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(k))==v for k,v in reg["digests"].items())
    old=n.read_json(PRE/"结项结果_SHA256.json")
    assert all(n.digest(PRE/k)==v for k,v in old.items())
    gate=read("独立复核与关口.json")
    concept=n.readl(HERE/"四类足踝同参数验收逐案.jsonl")
    ledger,counts=exact_ledgers()
    assert not gate["can_start_path"] and counts["path"]==0
    grid_log=coverage(collect(),ledger)
    par=pareto(list(candidates()))
    spans=suitability(concept,gate)
    traces=[]
    for q in gate["checks"]:
        if not q.get("accepted"):continue
        f=q["result"]
        geom=f["geometry"]
        traces.append(dict(trial=q["selection"]["id"] if "selection" in q else q["concept"],
            label=q.get("stage",q.get("selection",{}).get("event")),total_kg=q.get("selection",{}).get("total",q.get("total_kg")),
            pose=geom["body_pose"],active_deg=geom["motor_angles_deg"],theta_phi_deg=geom["theta_phi_deg"],
            ankle_axes_world=geom["ankle_axes_world"],ankle_origin_m=geom["ankle_origins_m"],
            signed_hold_Nm=f["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],opposite_axis_reaction_Nm=f["reaction_on_CPE_at_axes_Nm"],
            foot_on_CPE_force_at_E_N=f["foot_on_CPE_force_at_E_N"],foot_on_CPE_moment_at_E_Nm=f["foot_on_CPE_moment_at_E_Nm"],
            net_motors_Nm=f["torques_Nm"],motor_ground_force_Nm=f["motor_ground_force_at_E_Nm"],
            motor_ground_couple_Nm=f["motor_ground_couple_about_E_Nm"],
            motor_gravity_Nm=np.asarray(f["motor_gravity_at_nominal_E_Nm"])+f["motor_foot_gravity_transfer_Nm"],
            residual_N=f["force_error_N"],residual_Nm=f["moment_error_Nm"],headrooms=f["margins"]))
    write_csv("端点反作用与八轴数据.csv",traces)
    dump("阶段III停点.json",dict(state="not_started",reason="no independently verified formal 15 kg E0 plus E1 pair",
                 unused_17_budget=BOUNDS["path"],work_calls_17=0,evidence33=None))
    dump("验收与追溯.json",dict(previous=PREVIOUS,used=len(ledger),total_R6=PREVIOUS+len(ledger),
            by_package={k:counts[k] for k in BOUNDS},coverage=grid_log,official_E1_model_count=0,entire_leg_promoted=0,
            preregistered_inputs=reg["digests"],archive_verified=len(old),pareto_points=len(par),
            runtime={k:version(k) for k in ("numpy","scipy","matplotlib")},python=sys.version.split()[0]))
    (HERE/"复现说明.md").write_text("""# 复现说明

将 Python 脚本放在方案 B 下一个独立空目录，保留同级原始归档。设置 OPENBLAS_NUM_THREADS=1 和 OMP_NUM_THREADS=1。

运行 python -X utf8 -B -c "import joint_core; joint_core.register()"，随后依次运行 joint_fixed.py replay、joint_fixed.py grid、joint_fixed.py support、joint_search.py 15。14 和 13 kg 各运行 joint_fixed.py grid --mass <kg>、joint_search.py <kg>。随后运行 joint_concepts.py、joint_verify.py、joint_tradeoff.py、joint_concept_verify.py 和 joint_report.py。

复现本报告使用本次原始日志和逐案记录，只运行 joint_report.py。R0 首次已计求解、接口错误及重启扣减保留在原日志。修复版本直接重跑可得到不同的局部姿态。新求解须按相应项目授权计入预算。
""",encoding="utf-8")
    plot_summary(grid_log,concept,gate["checks"],par)
    report(gate,spans,ledger,counts,par)
    manifest={p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"}
    dump("结项文件_SHA256.json",manifest)
    print("report, links and archive",len(manifest),len(ledger),counts,flush=True)


if __name__=="__main__":
    main()

