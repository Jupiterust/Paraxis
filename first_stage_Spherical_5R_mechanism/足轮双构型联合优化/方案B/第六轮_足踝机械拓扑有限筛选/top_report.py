"""Read-only export of topology comparison, source checks and interface figure."""
from dataclasses import asdict
from collections import Counter
from importlib.metadata import version
import platform

from top_model import *


def link(label,file,root=HERE):
    return f"[{label}](<{(root/file).as_posix()}>)"


def show(x,dec=3):
    return "—" if x is None else f"{float(x):.{dec}f}"


def lines(direction):
    return n.readl(HERE/direction)


def cmin(rows,k):
    return min((x[k] for x in rows if x.get(k) is not None),default=None)


def metrics_for(fixed,wheels,paths,dense):
    names={}
    for row in fixed:
        v=BYNAME[row["name"]]
        f={x["stage"]:x for x in row["fixed_samples"]}
        air=row["air_samples"]
        wheel=next((x for x in wheels if x["name"]==v.name),None)
        paths2=[x for x in paths if x["hardware"]==v.name]
        ds=[x for x in dense if x["hardware"]==v.name]
        span=sum(x["stable_small_perturbations"] and x["sole_gap_mm"]>=0 for x in air)
        # Fix support rank separately from engineering viability.
        pressure=wheel["sample"]["terminal"]["tests"] if wheel else []
        allowed=[x for x in pressure if x["pressure"]["status"]==0]
        worst=next((x for x in pressure if x["state"]=="free_equilibrium"),None)
        head=dict(concept=v.name,reference=v.basis,level_status=f["level"]["status"],
                level_motor_Nm=f["level"].get("peak_Nm"),static_pass=sum(x["status"]==0 for x in f.values()),
                static_trials=len(f),fixed_zero_status=f["E1_exact"]["status"],air_clear_stable=span,
                minimum_of_air_ground_mm=cmin(air,"sole_gap_mm"),
                physical_E1=any(r["zero_pass"] for r in ds),added_mass_kg=2*sum(v.part_masses_kg),
                numerator_rank=1 if v.basis!="CPE" else 0,
                max_verified_17_horizon=max((x["joined_nodes"] for x in paths2),default=None),
                minimum_joined_17_terminal_N=cmin(paths2,"terminal_left_N"),
                max_verified_dense_horizon=max((x["joined_nodes"] for x in ds),default=None),
                minimum_dense_terminal_left_N=cmin(ds,"terminal_left_N"),
                tested_ref_as_450=bool(wheel),
                positive_A_ramp=bool(wheel and wheel["sample"]["zero"]["forces_rate_witness"] and wheel["sample"]["five"]["forces_rate_witness"]),
                wheel_stow_reactions=bool(allowed),
                free_450_ground_mm=(cmin(worst["clearance"],"sole_gap_mm") if worst else None),
                free_450_proxy_min_mm=min((min(x["plate_W_A_sample_mm"]) for x in worst["clearance"]),default=None)
                                       if worst else None,
                stop_settings_deg=v.stop_deg,
                remaining_mechanical_boundaries="no actual brackets, reference-line travel validation, restraint attachment, or continuous wheel route")
        names[v.name]=head
    return names


def figure(fixed):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(13,8),layout="constrained")
    laws,neutral=d.setup()
    for a,row in zip(ax.ravel(),fixed):
        v=BYNAME[row["name"]]
        s=home_for(CASES[0],v,laws,neutral)
        x=np.vstack((s["st"]["hip"][0],s["st"]["xyz"][0,:,:]))
        for i,j,color in [(0,1,"#315984"),(0,2,"#497893"),(1,4,"#16826c"),(2,3,"#8b643d")]:
            a.plot(x[[i,j],0],x[[i,j],2],color=color,linewidth=2)
        xy=s["stance"][0]
        a.plot(xy[0]+np.array([-.15,.03]),[xy[2]-.05]*2,color="#393b41",linewidth=4)
        if v.basis!="CPE":
            p=anchor_geom(s,v,0)
            L=np.array([p["A"],p["F"]])
            a.plot(L[:,0],L[:,2],"--",color="#bf4f28",linewidth=1.8)
            a.scatter(L[:,0],L[:,2],color="#bf4f28",s=18)
            a.set_title(v.name+(" · travel gate + stop" if v.engagement else " · finite spring line"))
        else:
            a.scatter([xy[0]],[xy[2]],s=32,color="#bf4f28")
            a.set_title(v.name+" · local ankle preload")
        a.set_aspect("equal")
        a.set_xlabel("x (m)");a.set_ylabel("z (m)")
        a.grid(alpha=.2)
    fig.suptitle("Paraxis · Registered analytical anchor locations at C021 level stance")
    fig.savefig(HERE/"六概念参考端接口示意.png",dpi=150)


def main():
    from top_space import main as space
    if not (HERE/"邻接扫掠与参考支链空间代理.csv").exists(): space()
    f=n.read_json(HERE/"六概念固定筛选.json")
    w=lines("切换独立分项.jsonl")
    p=n.read_json(HERE/"十七节点连续配载复验.json")
    v=n.read_json(HERE/"三十三节点连续配载复验.json")
    allpath=n.read_json(HERE/"卸载阶段验收.json")
    mc=n.read_json(HERE/"部件质量及轨距对照.json")
    c022=n.read_json(HERE/"C022同参数回位与轮式事件.json")
    diagnostics=n.read_json(HERE/"卸载末帧同姿态约束归因.json")
    fv=n.read_csv(HERE/"参考端差分独立验证.csv")
    opt=n.read_json(HERE/"筛选分数与连续试案.json")
    reg=n.read_json(HERE/"执行登记与输入指纹.json")
    assert all(n.digest(Path(k))==h for k,h in reg["inputs"].items())
    assert len(f)==6 and len(opt["selected_for_investigation"])<=2
    tall=Counter()
    ledger=[]
    for path in sorted(HERE.glob("账_*.jsonl"),key=lambda p:(p.stat().st_ctime_ns,p.name)):
        rows=n.readl(path)
        assert [x["call"] for x in rows]==list(range(1,len(rows)+1))
        for row in rows:
            tall[row["package"]]+=1
            ledger.append(dict(study_call=len(ledger)+1,cumulative_R6=6458+len(ledger)+1,source=path.name,**row))
    assert all(v<=LIMITS[k] for k,v in tall.items()) and len(ledger)<=2800
    import json
    with (HERE/"合并调用账.jsonl").open("x",encoding="utf-8") as file:
        for r in ledger:file.write(json.dumps(r,ensure_ascii=False)+"\n")
    fault=Counter(str(x["status"]) for x in ledger)
    summary=metrics_for(f,w,p,v)
    matrix=list(summary.values())
    table("概念比较矩阵.csv",matrix)
    selected=opt["selected_for_investigation"]
    frame_rows=[]
    for r in f:
        for scope,rows in (("fixed",r["fixed_samples"]),("flight",r["air_samples"]),("switch_isolated",r["wheel_snapshots"])):
            frame_rows.extend(dict(concept=r["name"],scope=scope,**x) for x in rows)
    table("六概念四工况需求逐帧.csv",frame_rows)
    table("卸载与加密逐帧.csv",[dict(concept=r["hardware"],scenario=r["label"],**t) for r in [*p,*v] for t in r["frames"]])
    table("轮式收纳与扫掠逐帧.csv",[dict(concept=x["name"],event=ev,**o) for x in w for ev in ("A5_stow","terminal")
                                  for o in x["sample"][ev]["sole_pitch_sweep"]])
    allnum=[x for x in [*p,*v] if x.get("zero_pass")]
    evidence=dict(ranked_trial_order=selected,number_tested_concepts=len(f),start_pass=sum(z["level_status"]==0 for z in matrix),
                  complete_E1_evidence=len(allnum),promoted=0,source_reg=reg["inputs"],
                  scripts={x.name:n.digest(x) for x in sorted(HERE.glob("top_*.py"))},
                  extra_dependency_fingerprints={str(x):n.digest(x) for x in
                      (PRIOR/"ank_events.py", PRIOR/"ank_return.py", Path(sys.modules["paraxis_round5_final"].__file__))},
                  runtime=dict(python=platform.python_version(),numpy=np.__version__,
                               scipy=version("scipy"),matplotlib=version("matplotlib")),
                  same_pose_diagnostics="卸载末帧同姿态约束归因.json",
                  track_control_events="C022同参数回位与轮式事件.json",
                  call_budget=dict(by_package=tall,used=len(ledger),previous=6458,total=6458+len(ledger),limit=2800,
                  status=fault),core_results=matrix,
                  scope="no native verification, local finite hardware screen, no D/E motion promotion")
    dump("验收结论与追溯.json",evidence)
    fixed_links=" · ".join([link("固定姿态全量","六概念固定筛选.json"),link("六概念逐帧","六概念四工况需求逐帧.csv"),
                           link("筛选矩阵","概念比较矩阵.csv"),link("锚点与自由度","锚点轴线闭环及自由度.csv")])
    mass_links=" · ".join([link("质量与轨距对照","部件质量及轨距对照.csv"),link("数值验收","验收结论与追溯.json"),
                         link("调用日志","合并调用账.jsonl"),link("复现说明","复现说明.md")])
    lines_out=[f"""# Paraxis 足踝机械拓扑有限筛选结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

六个概念中 **{evidence['start_pass']} 个**通过 C021 的 800 mm 水平站立静力验收。B2（OC 参考＋有限弹性）与 C2（OC 参考＋条件接合＋本地止挡）进入同参数连续试验。本轮试案尚未接通零载单足支撑、合格的脚掌收纳和 5 N 首辅轮接力，整机维持 **0 晋级**。

## 1. 模型、接口和固定姿态

全轮使用固定原生 Roll-first 14 mm 偏置轴序，实际左右轴点逐帧输出。共点原始数学结果保留为历史轴序对照。各新概念统一比较 15 kg、μ=0.45、5 mm CoP 留边、5 mm 压力单元与 100 kPa 数值上限，使用 θ±10°、主动±50°、**11.16 N·m**。估计新增部件质量从原 [0,0,75] mm 机身预算中扣除，足板端硬件计入鞋侧惯性参考和重力矩。实际支承强度、温升、硬件角域和轴间隙仍需证据。

A 的两轴弹性在 CPE 和足板间闭合。B/C 采用 OC 或 OD 孤立径向锚点与鞋端局部坐标的球铰—轴向导杆—球铰模型。活动导杆的长度变量独立，长度位置方程秩 1，对足踝 2 个姿态自由度无额外硬约束。C 的行程门以截断线性弹簧表示，开口时力为零，接通点弹簧力与储能连续。独立收纳限位接触时另有一个单边约束，其抗向反力和接通／释放载荷须从真实几何继续验证。原生轴点、候选锚点、各帧位置闭合、力臂和参考端反力保存。锚点连杆长度导数的独立差分最大差 **{max(float(x['max_difference_m_per_rad']) for x in fv):.2e} m/rad**。

| 变体 | 800 mm 水平峰值（N·m） | 固定临界样点通过 | 正净空且局部稳定的空载代表工况 | 新增质量（kg，假设） |
|---|---:|---:|---:|---:|
"""]
    for x in matrix:
        lines_out.append(f"| {x['concept']} | {show(x['level_motor_Nm'])} | {x['static_pass']}／{x['static_trials']} | {x['air_clear_stable']}／3 | {x['added_mass_kg']:.3f} |\n")
    lines_out.append(f"""
固定临界样点包含等效预紧选取用的双足及零载 E1 端点，零载 E1 均未通过。选取 B2 与 C2 用于比较较简单的连续弹性与带接合／收纳的构型，参数取同一套归档预紧、刚度、触发行程和限位。六类实体安装位置是可定位的几何输入，未赋予未验证的实体承力能力。

{fixed_links} · {link("安装接口示意","六概念参考端接口示意.png")}

## 2. 同参数卸载与零载回位

| 概念 | 17 节点试验的最长连续前缀 | 17 节点完整试案最低左足余载（N） | 加密复算通过节点 | 加密末帧余载（N） |
|---|---:|---:|---:|---:|
""")
    for name in selected:
        q=summary[name];dr=next((x for x in v if x["hardware"]==name),{})
        lines_out.append(f"| {name} | {q['max_verified_17_horizon']} | {show(q['minimum_joined_17_terminal_N'])} | {dr.get('joined_nodes','—')}／{dr.get('planned_nodes','—')} | {show(dr.get('last_L_N'))} |\n")
    lines_out.append(f"""
先调整 17 节点的姿态，再逐节点求解有限面积的压力分配，并限制相邻帧载荷变化。加密复算插入中点并重新求解。B2 走完了计划的减载姿态序列，末帧左足仍有余载。C2 在原零基第 15 个节点的逐点联合约束求解中首次失败。先前部分同时求解全组压力的尝试达到时限。载荷变化在所声明的 2 s 准静态参数化下验算，连续物理时间中的冲击与阻尼尚待验证。

""")
    for item in v:
        ok=[x for x in item["frames"] if x["status"]==0]
        st=ok[-1]
        loads=st["forces_N"][0][0]
        peak=max(x["peak_Nm"] for x in ok)
        friction=max(x["max_friction_utilization"] for x in ok)
        lines_out.append(f"- {item['hardware']} 的加密有效区间内，八轴持续力矩最小裕量 **{CAP-peak:.3f} N·m**，最大摩擦利用率 **{friction:.3f}**。末帧左足合力为 **({', '.join(show(j) for j in loads)}) N**。\n")
    for item in diagnostics:
        if item["event"]!="dense_prefix_end":
            continue
        variants=item["checks"]
        text0="，".join(f"{label} {show(variants[key].get('left_normal_N'))} N"
                        for label,key in (("保持真实踝轴","physical"),
                                          ("仅放开左踝","without_left_roll_pitch"),
                                          ("仅放开右踝","without_right_roll_pitch"),
                                          ("双侧理想踝","ideal_ankle_reaction")))
        lines_out.append(f"- {item['hardware']} 末帧右足独立支撑所需 CoP 对有效足底的几何余量 **{item['right_sole_CoP_geometry_margin_mm']:+.3f} mm**。同姿态独立最小左脚法向载荷为{text0}。该归因对照保留有限承压面积、摩擦、CoP 和电机约束，取消相邻帧载荷限制。\n")
    first_failure=next(r for r in diagnostics if r["event"]=="first_17_node_failure")
    right_mode=first_failure["checks"]["without_right_roll_pitch"]
    lines_out.append(f"- {first_failure['hardware']} 的零基第 {first_failure['source_step']} 节点取消相邻载荷限制后仍无解。仅解除右踝 Roll／Pitch 平衡时可恢复双足静力，左足仍需 **{show(right_mode.get('left_normal_N'))} N**。该节点右足独立支撑的 CoP 几何余量为 **{first_failure['right_sole_CoP_geometry_margin_mm']:+.3f} mm**。\n")
    lines_out.append(f"""
空载代表工况逐脚记录稳定性、势能 Hessian 和对地／板轮净空。孤立回位点只能用于诊断重力、夹角和预紧变化。三阶段连续离地与再接地尚待建立。

{link("卸载约束同姿态诊断","卸载末帧同姿态约束归因.json")} · {link("17 节点试案","卸载阶段验收.json")} · {link("17 节点联合载荷","十七节点连续配载复验.json")} · {link("加密复核","三十三节点连续配载复验.json")} · {link("卸载与加密逐帧","卸载与加密逐帧.csv")}

## 3. 收纳姿态、板轮空间及首辅轮接力

""")
    for row in w:
        sample=row["sample"]
        j=[len([x for x in sample[e]["exact_rows"] if x["status"]==0]) for e in ("zero","five")]
        lines_out.append(f"- **{row['name']}** 的孤立首辅轮零载定姿与正载定姿，各做 11 个 0～5 N 定力步，分别通过 **{j[0]}／11、{j[1]}／11**。\n")
        for t in sample["terminal"]["tests"]:
            clearance=t["clearance"]
            motors=t["pressure"].get("peak_Nm")
            lines_out.append(f"  - 450 mm 的 {t['state']}，两脚中最小地面净空 **{min(q['sole_gap_mm'] for q in clearance):.3f} mm**，板轮代理最小有符号净距 **{min(min(q['plate_W_A_sample_mm']) for q in clearance):.3f} mm**，八轴静力峰值 **{show(motors)} N·m**。\n")
    lines_out.append(f"""
固定足板参考姿态复现 **约 7.439 mm** 的板轮代理重叠。收纳脚的局部 Pitch 扫掠用有限宽圆柱与板体网格，保存采样最小值和保守下界。C2 所得 450 mm 轮组配载是孤立数值见证，安全收纳仍缺双脚各 ≥20 mm 的同时证据，39 mm 为提高目标。正向仅检查了孤立首触与加载姿态，反向仅保留相关事件位置，双方均缺连续接力见证。现有 CAD 的 C021 锚点、CPE／DP 回接、跨腿、支承与止挡外形还需同帧三维核对，当前空间结论限于所列解析几何。

{link("轮组分项验收","切换独立分项.jsonl")} · {link("板轮扫描","轮式收纳与扫掠逐帧.csv")} · {link("参考支链与跨腿代理","邻接扫掠与参考支链空间代理.csv")} · {link("前序 86.230 N 失败对照","切换精确配载与收纳反力.jsonl",PRIOR)}

## 4. 质量、轨距对照及停点

各概念在 C022 重新检查相同的 800 mm 水平站立、卸载末帧、450 mm 孤立收纳姿态。B2、C2 做 15／14／13／12 kg 固定机身减重与统一缩放对照。保留八台电机 6.24 kg 的工况单列剩余机身质量、部件位置、质心、重力及估计惯量。均沿用同一套 C021 参数。定姿敏感性不得用于声明低质量整段通过。

""")
    for name in selected:
        for case in CASES:
            m0=[q for q in mc if (q["hardware"],q["case"],q["event"],q["method"])==(name,case,"unload_16","body_only")]
            if m0:
                lines_out.append(f"- {name}／{case} 固定末帧在 15／14／13／12 kg 的左足最小余载为 **{'／'.join(show(q.get('left_foot_N')) for q in m0)} N**。“—”对应该帧未获得合规解。\n")
    for r in c022:
        air_ok=sum(a.get("stable_small_perturbations",False) and a.get("sole_gap_mm",-1000.)>=0 for a in r["air"])
        test=r["wheel"][-1].get("solution",{}).get("tests",[])
        z=next((q for q in test if q["state"]=="free_equilibrium"),None)
        force_count=sum(x.get("solution",{}).get("status")==0 for x in r["wheel"][:2])
        gap=min((x["sole_gap_mm"] for x in z["clearance"]),default=None) if z else None
        lines_out.append(f"- {r['hardware']}／C022 的 3 个回位工况中有 **{air_ok}** 个同时取得正净空和局部稳定。0 N、5 N 两个定姿下有 **{force_count}** 个通过配载。450 mm 自由回位对地最小净空 **{show(gap)} mm**。\n")
    lines_out.append(f"""
{link("C022 同参数回位与轮式事件","C022同参数回位与轮式事件.json")}

## 5. 余下的机械证据

- B2 保留为卸载诊断对照。固定两脚起姿可通过，左脚余载和空载回位限制了完整动作。
- C2 保留为条件接合与轮式收纳对照。报告中的新增质量和止挡承力是模型输入和计算结果，实际安装支承、限位接触容差、导杆行程、横向侧载和冲击仍缺实体证据。
- 参考支链与跨腿距离使用杆身及轮组代理。两个入选概念的左支链在所试首辅轮接载收纳姿态与主轮代理出现约 **19.0 mm** 重叠。尺寸依据为简化圆杆和圆柱。完整机械扫掠和实际载荷传递尚待证实。
- 先证实同一参数下能完成卸载、回位与 0～5 N 首辅轮交接，再用同帧数据审查参考支链、鞋底保留接触区及轮组安装空间。现阶段保留 C021 为主、C022 为轨距对照。

本轮 **{len(ledger):,}／2,800** 次调用，计入第六轮累计 **{6458+len(ledger):,}／24,000**。外层、内层、异常和失败均按实际调用登记。分包分别为固定 **{tall['fixed']}**、卸载与零载路径 **{tall['path']}**、切换 **{tall['wheel']}**、质量 **{tall['mass']}**、独立复核 **{tall['verify']}**。输入指纹核对一致。

{mass_links}

**当前停在三方联合审核。** SolidWorks 原装配、几何参数和既有阶段结论保持原档。
""")
    with (HERE/"Paraxis_足踝机械拓扑有限筛选结项报告.md").open("x",encoding="utf-8") as file:file.write("".join(lines_out))
    with (HERE/"复现说明.md").open("x",encoding="utf-8") as file:file.write("""# 复现说明

在方案 B 目录下新建空研究目录并将这些 top_*.py 脚本复制进去，保留其他归档目录。设置 OPENBLAS_NUM_THREADS=1 和 OMP_NUM_THREADS=1。按下列顺序运行。每个调用受工作包与概念上限控制。分阶段日志可核对是否使用了后续恢复入口。

```text
python -X utf8 -B top_fixed.py
python -X utf8 -B top_path.py
python -X utf8 -B top_wheel.py
python -X utf8 -B top_check.py geometry
python -X utf8 -B top_check.py mass
python -X utf8 -B top_c022.py
python -X utf8 -B top_continuity.py
python -X utf8 -B top_continuity.py --dense
python -X utf8 -B top_diagnose.py
python -X utf8 -B top_space.py
python -X utf8 -B top_report.py
```

输入 SHA-256、版本、预算、允许参数和确定性初值见执行登记。合并日志保留轮转、失败、报错、限时和继续运行入口产生的调用。正文所列前缀在已采样配载条件下有效，实体测量数据只引用原档中匹配的机构及样点。
""")
    with free_roll_model():figure(f)
    artifacts={x.name:n.digest(x) for x in sorted(HERE.iterdir())
               if x.is_file() and x.name!="结项结果_SHA256.json"}
    dump("结项结果_SHA256.json",dict(artifacts=artifacts,
         purpose="foot-ankle topology study run and output evidence hashes"))
    print("outputs",len(ledger),tall,selected,flush=True)


if __name__=="__main__":
    main()