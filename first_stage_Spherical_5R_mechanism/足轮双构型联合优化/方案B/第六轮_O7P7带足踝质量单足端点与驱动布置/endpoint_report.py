"""Deterministic reporting for v1.0's all-five-pass stop at gate B."""
import csv
import json
import platform
import re
import scipy
from endpoint_model import *

TITLE=STEM+"专项结项报告.md"


def link(filename,title):
    return f"[{title}](<{(HERE/filename).as_posix()}>)"


def dump(name,obj):
    fp=HERE/name
    tmp=fp.with_name(fp.name+".tmp")
    tmp.write_text(json.dumps(obj,ensure_ascii=False,default=n.jsval,allow_nan=False,indent=2)+"\n",
                   encoding="utf-8")
    tmp.replace(fp)


def table(name,rows):
    path=HERE/name
    tmp=path.with_name(path.name+".tmp")
    n.tab(tmp,rows)
    tmp.replace(path)


def nval(v,nd=6):
    return "—" if v is None else f"{v:.{nd}f}"


def flat(rec):
    base={key:rec.get(key) for key in ("hardware","side","event","accepted","branch_source","pose","stage",
                                     "critical_axis","path_lift_mm","linked_independent_check_label")}
    if not rec["accepted"]:
        return dict(base,closest=rec.get("closest"))
    return dict(base,**rec["data"])


def summary(rows,all_trials):
    by={("shared","E0") if r["event"]=="E0" else (r["side"],r["event"]):r for r in rows}
    assert len(by)==5 and all(r["accepted"] for r in rows)
    for r in rows:
        da=r["data"]; w=np.array(da["required_leg_Nm"])
        assert r["critical_axis"]==MOTORS[np.argmax(abs(w))]
        assert da["peak_leg_Nm"]<=11.1600001
        assert np.max(abs(np.asarray(da["active_angles_deg"])))<=49.0000001
        assert max(da["peak_pressure_kPa"])<=80.000001
        assert da["mass_kg"]==15.
    checkpoints=[]
    for k in [("shared","E0"),*list(product(SIDES,EVENTS))]:
        r=by[k]
        d=r["data"]; m=d["min_margins"]
        delta=r["original_to_reselected"]
        final=np.array(d["signed_ankle_Roll_Pitch_Yaw_Nm"])
        actual=f"{max(d['combination_utilization']):.4f}"
        geo=f"{max(0.,m['active49_deg']):.6f}"
        before=delta["old_peak_Nm"] if delta else None
        checkpoints.append(dict(key=k,earlier_leg_Nm=before,new_leg_Nm=d["peak_leg_Nm"],
           leg_margin=m["continuous_motor_Nm"],pitch_abs=max(abs(final[:,1])),
           roll_abs=max(abs(final[:,0])),yaw_abs=max(abs(final[:,2])),
           active_margin=m["active49_deg"],combo=max(d["combination_utilization"]),polygon_fraction=None,
           cop=m["CoP_mm"],pressure=max(d["peak_pressure_kPa"]),peak_name=r["critical_axis"],
           peak_idx=int(np.argmax(abs(np.asarray(d["required_leg_Nm"]))))))
    return checkpoints


def report(reg,checks,result,ledger,source_flags,guard):
    rows0=checks["rows"]
    decisions=summary(rows0,result)
    w0=reg["hardware"]; wt=sum(q["kg"] for q in w0["parts"])*2
    old=read("A_原姿态回归与三层复配.json")
    f0=checks["checks"][0]["complete"]["actual"]
    rest=f0["hw"]["remaining_after_kg"]
    tcounts=Counter(r["part"] for r in ledger)
    ort=read("B_本地AA2_五事件验收.json")
    normals=[(h["side"],h["cam_required_mm"]) for h in old["AP2_CAM"]]
    proof={("shared","E0") if v["event"]=="E0" else (v["side"],v["event"]):v["valid"] for v in checks["checks"]}
    new_proj={a["key"]:a for a in decisions}
    minimum=min(a["leg_margin"] for a in decisions)
    gross=max(a["pressure"] for a in decisions)
    text=[
        "# Paraxis O7P7 带足踝质量的单足端点重选与驱动布置归因专项结项报告",
        "",
        "**v1.0 · 2026-12-01 · 提交三方联合审核**",
        "",
        "本地 **AA2 保持原质量、安装、传动与容量，共同 E0 和左右四个单足事件均取得独立验收见证**。"
        "按签批的第一停点进入结项。推荐 AA2 一套供下一阶段连续路径研究，整机晋级 0 项。",
        "",
        "## 一、归档回归与固定输入",
        "",
        f"前序 {reg['archived_file_count']} 个文件指纹全部一致。A 包复现原 AA2 的左右共同 E0、原双侧第 15 节点和第 16 节点阻断。"
        f"触地末帧的质量层必要腿轴峰值 **11.545026 N·m**，高出 **0.385026 N·m**。"
        f"AP2-CAM 的历史诊断独立回放，质量层超额 **0.299012 N·m**，首次受阻所需凸轮力臂 "
        f"**{min(a[1] for a in normals):.3f}～{max(a[1] for a in normals):.3f} mm**，概念上限为 20 mm。",
        "",
        f"AA2 双侧新增 **{wt:.3f} kg**，以同一机身位置的剩余机身预算抵销，15 kg 下余量 **{rest:.3f} kg**。"
        "每侧返查原 Pitch 电机 0.310 kg 和减速壳体 0.0805 kg，均固定 CPE；原 0.180 kg 足板保留。"
        "部件和重力传力模型使用冻结的左右镜像轴点及归档刚体。净 Pitch 受 16 N·m 任务上限，"
        "Roll ±5／Pitch ±21 N·m 及 32 边内接双轴容量属于概念硬件假设。额定保持、电流、热与实际安装空间仍待实证。",
        "",
        link("执行登记与锁定输入.json","签批指纹、七个同源初值及分包登记")+" · "+
        link("A_原姿态回归与三层复配.json","原姿态回归与 AP2-CAM 对照")+" · "+
        link("AA2原安装与部件质量账.csv","逐件质量、原点和所属刚体"),
        "",
        "## 二、五项独立验收",
        "",
        "| 事件 | 原姿态必要腿矩 N·m | 重选腿轴峰值 N·m | 腿矩余量 N·m | 净 Pitch／Roll 幅值 N·m | 主动角余量 ° | 双轴组合利用率 | 临界腿轴 |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for a in decisions:
        side,event=a["key"]
        name="共同 E0" if event=="E0" else f"{'右' if side=='R' else '左'}足承载／{'对侧触地零载' if event=='ground' else '对侧离地 5 mm'}"
        arc=max(0.,a["active_margin"])
        frac=max(proof[a["key"]]["polygon_fraction"])
        text.append(f"| {name} | {nval(a['earlier_leg_Nm'])} | {a['new_leg_Nm']:.6f} | {a['leg_margin']:.6f} | "
                    f"{a['pitch_abs']:.6f}／{a['roll_abs']:.6f} | {arc:.6f} | {a['combo']*100:.3f}%（包络分面 {frac*100:.3f}%） | {a['peak_name']} |")
    text+=[
        "",
        f"所有端点的最小腿矩余量为 **{minimum:.6f} N·m**。"
        f"共同 E0 高 800 mm、机身水平，两脚各承载 **{f0['foot_load_N'][0][2]:.3f} N**。"
        "四个事件分别在相同事件足印下独立求解，对侧逐格零载，承载足独承 147.15 N，四轮保持离地。"
        f"对应见证的最大单格压力为 **{gross:.3f} kPa**。触地端点的净 Pitch、主动角和组合容量仍接近上界。",
        "",
        "每个事件使用七个同源起点、同一机身姿态域和迭代上限。外层利用单足静力确定的合力与合矩，"
        "内层用有效足底压力模型复配并交换 HiGHS 求解基作独立验证。"
        "直接计算的八轴、带质量接触 LP 的净力矩、作用反作用及额外部件重力虚功逐项核查。"
        "表中的峰值是已独立复核的最低已知结果。接近零的角度、力矩和压力余量按数值边界披露。"
        "完整多初值轨迹、失败解和其余合格见证均保存。",
        "",
        link("五事件验收矩阵.csv","五事件全量同帧验收")+" · "+link("独立验收与三层复算.json","双求解基配载、有限差分和矩阵")+" · "+
        link("B_本地AA2_外层逐次搜索.jsonl","七初值与失败状态")+" · "+link("B_本地AA2_五事件验收.json","关口 B 原始验收及保留见证"),
        "",
        "## 三、同姿态归因、门控及预算",
        "",
        "归因表把重新选姿后同帧的理想踝模型、仅加入 AA2 质量的模型和 AA2 完整模型并列。"
        "单足端点上，质量与质心改变当帧合力矩及腿轴力矩，完整局部传动容量约束限定其可达性。"
        "AA2 固定原硬件时，重选使原触地阻断消失。仍需按后续路径任务验证端点之间的连续可达性、接触和前缀。",
        "",
    ]
    gg=[g for g in guard if g["supplemental_pose"]["passed"]]
    if len(gg)==4:
        min_guard_leg=min(x["supplemental_pose"]["fresh"]["margins"]["continuous_motor_Nm"] for x in gg)
        text += ["四个单足事件另各取一组内缩姿态，主动角至少留 0.002°、净 Pitch 至少留 0.005 N·m、"
                 "组合容量分面至少留 0.020%，均通过双求解基复配。"
                 f"这组同硬件见证的最小腿矩余量为 **{min_guard_leg:.6f} N·m**，用于排除角限及容量边界的舍入影响。",
                 "",link("临界内缩复配及理想层必要扳手.json","内缩姿态与理想层静力反解"),""]
    skips=[v for v in rows0 if "issue" in v["ideal_at_same_pose"]]
    if skips:
        ls="、".join(q["side"]+"/"+q["event"] for q in skips)
        needs=[x["bare_model_diagnostics"]["required_pitch_Nm"] for x in guard]
        text +=[f"在 AA2 重选姿态 {ls} 上，移除新增足踝质量后的唯一单足合力与合矩对应净 Pitch "
                f"**{min(needs):.3f}～{max(needs):.3f} N·m**，超过 16 N·m。"
                "理想层求解器返回状态 4，另用静力反解定位实际约束。跨不可行层的差值单独保留为诊断。",
                ""]
    text += [
        "五项独立通过，C 质量位置诊断与 D 新传动布置按任务书停点留空。"
        "本专项引用原 AA2 的 450 mm 定姿和轮式空间证据，实际锁止、扫掠及安装仍待验证。",
        "",
        f"实际调用 **{len(ledger)}／800** 次，第六轮累计 **{OLD+len(ledger):,}／24,000** 次。"
        f"A／B／C／D／独立复核分别为 **{tcounts['A']}／{tcounts['B']}／{tcounts['C']}／{tcounts['D']}／{tcounts['I']}** 次。"
        "本次成果锁定在五个数学端点及三方审核关口。",
        "",
        link("原姿态与重选三层八轴归因.csv","全精度三层及姿态差值")+" · "+link("专项关口总账.json","关口、推荐及证据级别")+" · "+
        link("合并调用账.jsonl","逐次调用及失败账")+" · "+link("复现说明.md","复现与版本")+" · "+
        link("结项输出_SHA256.json","成果校验清单"),
    ]
    (HERE/TITLE).write_text("\n".join(text)+"\n",encoding="utf-8")
    return decisions


def build_report():
    reg=read("执行登记与锁定输入.json")
    assert all(n.digest(Path(p))==v for p,v in reg["sha"].items())
    assert len(pinned())==63
    check=read("独立验收与三层复算.json")
    flags=read("B_本地AA2_五事件验收.json")
    assert len(flags)==5 and all(r["passed"] for r in flags.values())
    assert check["accepted"]==5
    assert all(len(read(f"B_本地AA2_{side}_{e}_端点见证.json")["independent"])>=1 for side,e in product(SIDES,EVENTS))
    calls=list(book())
    ret={ (f.name.replace("返回_","调用_",1),a["number"]):a["status"]
          for f in HERE.glob("返回_*.jsonl") for a in n.readl(f)}
    ledger=[dict(q,status=ret.get((q["file"],q["number"]),"started_without_return")) for q in calls]
    cnt=Counter(q["part"] for q in ledger)
    assert all(0<=cnt[k]<=v for k,v in LIMIT.items()) and len(ledger)<=800
    assert cnt["C"]==cnt["D"]==0
    (HERE/"合并调用账.jsonl").write_text("".join(json.dumps(q,ensure_ascii=False,default=n.jsval)+"\n" for q in ledger),
                                        encoding="utf-8")
    payload=check["rows"]
    guard=read("临界内缩复配及理想层必要扳手.json")
    assert len(guard)==4
    table("五事件验收矩阵.csv",[flat(r) for r in payload])
    comparison=[]
    for r in payload:
        comparison.append(dict(side=r["side"],event=r["event"],hardware=r["hardware"],current_pose=r["pose"],
           ideal=r["ideal_at_same_pose"],mass_only=r["mass_only_at_same_pose"],complete_AA2=r["data"],
           mass_minus_ideal=r["mass_minus_ideal"],complete_minus_mass=r["actual_minus_mass"],
           posture_change_same_hardware=r["original_to_reselected"],
           ideal_required_wrench_diagnostic=next((x["bare_model_diagnostics"] for x in guard if (x["side"],x["event"])==
                   (r["side"],r["event"])),None)))
    table("原姿态与重选三层八轴归因.csv",comparison)
    original=check["checks"][0]["complete"]["actual"]["hw"]
    table("AA2原安装与部件质量账.csv",original["parts"])
    wref=read(PRE/"450毫米候选收纳质量与包络定姿.json")
    dump("450毫米AA2历史定姿参考.json",[w for w in wref["cases"] if w["candidate"]=="AA2"])
    days=f"Python {platform.python_version()}，NumPy {np.__version__}，SciPy {scipy.__version__}。"
    (HERE/"复现说明.md").write_text(
        "# O7P7 端点重选 v1.0 复现\n\n在方案 B 的同层独立目录保留本专项 Python 脚本及历史输入的路径结构。"
        "以下顺序写入新目录。已完成阶段的输出随调用账保存。"
        "几何分支沿用归档的解析闭合，外层 SLSQP 和完整承压 LP 均在启动前计账。\n\n"
        "```powershell\n$env:PYTHONIOENCODING='utf-8'\npython endpoint_model.py\n"
        "python endpoint_search.py\npython endpoint_audit.py\npython endpoint_guard.py\npython endpoint_report.py\n```\n\n"
        +days+"固定记录初值，无随机搜索。结果停在签批第一停点。\n",encoding="utf-8")
    selected=report(reg,check,payload,ledger,flags,guard)
    dump("专项关口总账.json",dict(count=len(ledger),phase_counts=dict(cnt),short_status="AA2五项端点独立验收通过",
         options=dict(A=True,B=True,C="按停点未开包",D="按停点未开包",I=True),
         prior=OLD,cumulative=OLD+len(ledger),limits=LIMIT,selection=selected,
         input_files_hash=reg["sha"],recommended=["AA2"],robot_promotion=0,
         guarded_event_passes=sum(g["supplemental_pose"]["passed"] for g in guard),
         evidence="固定概念参数下的五个独立准静态端点；真实保持能力与连续路径待验证",note="终点条件各自独立，未计算连接路径"))
    p=HERE/"结项输出_SHA256.json"
    dump(p.name,{f.name:n.digest(f) for f in HERE.iterdir() if f.is_file() and f!=p})
    vals=re.findall(r"\]\(<([^>]+)>\)",(HERE/TITLE).read_text(encoding="utf-8"))
    assert all(Path(i).is_file() for i in vals)
    print("report",len(ledger), dict(cnt),[(x['key'],x['new_leg_Nm']) for x in selected],flush=True)


if __name__=="__main__":
    build_report()

