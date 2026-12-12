"""Independent paired margin audit, final report and checkable ledgers."""
import re
import csv
import platform
import scipy
from jm_handoff import *

REPORT=STEM+"数学结项报告.md"


def link(f,desc):
    return f"[{desc}](<{(HERE/f).as_posix()}>)"


def continuity(track):
    out=[]
    for a,b in zip(track,track[1:]):
        g=p.mount_check(track[0],a,b)
        out.append(dict(a=tag(a),b=tag(b),path=b["path_id"],from_stage=a["stage"],to_stage=b["stage"],**g))
    return out


def create_index(track,base):
    values=np.asarray([vals(q) for q in track])
    j=np.argmax(values,axis=0)
    rows=[]
    for name,i in zip(LABEL,j):
        v=track[i]
        rows.append(dict(metric=name,path=v["path_id"],station=tag(v),index=int(i),baseline=vals(base[i]),
                         simultaneous=vals(v),formal_margin=HARD-vals(v),exploratory_margin=TARGET-vals(v),
                         pressures=v["peak_pressure_kPa"],both_ankle_RollPitchYaw_Nm=v["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                         legs=v["net_legs_Nm"],active_relative_deg=v["state"]["motor_angles_deg"]))
    return rows


def check_formal(r):
    assert r["accepted"]
    m=vals(r)
    assert np.max(m-HARD)<1.e-6
    w=r["margins"]
    assert w["CoP_mm"]>=-1.e-6 and w["friction"]>=-1.e-7
    assert min(np.ravel(r["state"]["W_A_floor_mm"]))>.05-1.e-7
    assert max(r["force_error_N"],0.)<=1.e-5 and r["moment_error_Nm"]<=1.e-6
    assert r["state"]["ankle_closure_mm"]<=.05000001
    delta=r["errors"]["added_virtual_work"]
    assert max(delta["motor_error_Nm"],delta["ankle_axis_error_Nm"])<1.e-6
    g=np.asarray(r["ground_grid_N"])
    assert g[:,2].min()>=-1.e-9
    assert abs(np.asarray(r["state"]["theta_phi_deg"])[...,0]-90.).max()<=10.+1.e-7
    if r["zero"]:
        k=u.support(r["side"])
        assert np.max(abs(g[(1-k)*CELLS:(2-k)*CELLS]))<=1.e-5
        assert abs(r["foot_load_N"][k][2]-TOTAL)<=1.e-5
        assert r["CoP_world_m"][1-k] is None
    assert abs(r["state"]["foot_lowest_mm"][1-u.support(r["side"])]-1000*r["lift_m"])<=1.e-6


def midpoint_probe(track,i,cfg,bd,wt,lp):
    a,b=track[i:i+2]
    t=(a["s"]+b["s"])*.5
    q=(np.asarray(a["pose"])+b["pose"])*.5
    z=(a["lift_m"]+b["lift_m"])*.5
    f=p.fframe(a["side"],q,"E_neighborhood",i,z,zero=a["zero"] or b["lift_m"]>0.,sample=t,path=a["path_id"])
    grid,dp=p.contact_guess(cfg,bd,wt,f,a,b,.5)
    row=p.check(lp,cfg,bd,wt,f,f"{a['side']}/{i}/E-neighborhood",values=grid)
    if not row["accepted"]:
        row=actual_press(lp,cfg,bd,wt,f,a,75.)
    if row["accepted"]:
        check_formal(row)
    return dict(index=i,used_interpolant="local coordinate midpoint check",additional=f,correction=dp,case=row)


def audit():
    D=read("D_双侧最终路径和取舍矩阵.json")
    old=prev()
    cfg,bd=u.setup(); wt=e.spec()
    lp=Budget("E","临界同帧复配虚功及移界")
    nested={}
    rows=[];edges=[];extrema=[]
    for side in SIDES:
        tr=select(D,side)
        B=read(f"B_{side}_全程定姿重配.json")
        assert len(tr)==len(old[side])==len(B)==81
        assert tr[0]["ground_grid_N"]==B[0]["ground_grid_N"]
        for y in tr:
            check_formal(y)
        neighboring=continuity(tr)
        assert all(v["accepted"] for v in neighboring)
        Bconnections=continuity(B)
        assert all(v["accepted"] for v in Bconnections)
        edge=tr[64]
        assert edge["zero"] and tr[-1]["zero"] and edge["lift_m"]==0. and abs(tr[-1]["lift_m"]-.005)<1.e-12
        snapshot=[]
        wheel_ext=[]
        rare=measured_crit(tr)
        maximum_cell=int(np.argmax([a["max_cell_force_delta_N"] for a in neighboring]))
        for i,labels in rare.items():
            q=tr[i]
            fr=frame(q)
            held=p.check(lp,cfg,bd,wt,fr,f"{side}/{i}/E/frozen",values=q["ground_grid_N"])
            audit=p.check(lp,cfg,bd,wt,fr,f"{side}/{i}/E/DS",ref=np.asarray(q["ground_grid_N"]),method="highs-ds")
            if not audit["accepted"]:
                audit=p.check(lp,cfg,bd,wt,fr,f"{side}/{i}/E/IPM",ref=np.asarray(q["ground_grid_N"]))
            assert held["accepted"] and audit["accepted"]
            assert np.max(abs(vals(held)-vals(q)))<1.e-6
            signprobe=p.mirror_check(lp,cfg,bd,wt,q)
            assert signprobe["passed"]
            diff=np.asarray(audit["ground_grid_N"])-q["ground_grid_N"]
            snapshot.append(dict(i=i,station=tag(q),labels=labels,proof=held,other_pressure=audit,
                                 mirrored=signprobe,peak_cell_redistribution_N=abs(diff).max(),
                                 before=vals(old[side][i]),with_pressure=vals(B[i]),with_pose=vals(q)))
        sample_gaps=set([maximum_cell])
        for i,labels in rare.items():
            if i in (0,64,66,72,80) and not any(v in LABEL for v in labels):
                continue
            if i:
                sample_gaps.add(i-1)
            if i<80:
                sample_gaps.add(i)
        for i in sorted(sample_gaps):
            wheel_ext.append(midpoint_probe(tr,i,cfg,bd,wt,lp))
        assert all(x["case"]["accepted"] for x in wheel_ext)
        extrema_side=create_index(tr,old[side])
        extrema+=extrema_side
        a0=np.array([vals(a) for a in old[side]]).max(axis=0)
        b0=np.array([vals(b) for b in B]).max(axis=0)
        d0=np.array([vals(g) for g in tr]).max(axis=0)
        registered_review=[x["case"] for x in wheel_ext]
        final=np.maximum(d0,np.array([vals(y) for y in registered_review]).max(axis=0)) if registered_review else d0
        nested[side]=dict(path=D[side]["chosen"]["id"],by_frame=snapshot,critical_interval_checks=wheel_ext,
             max_bound_a=a0,max_bound_b=b0,max_bound_d=d0,max_bound_e=final,
             terminal_support=edge["foot_load_N"],last_clearance_mm=tr[-1]["lift_m"]*1000,
             frame_count=len(tr),reallocated_node_count=len(B),
             zero_start_reused=True,
             min_margins_hard=HARD-final,meets_exploration=final<=TARGET+1.e-7,
             pressure_continuity_max_N=max(q["max_cell_force_delta_N"] for q in neighboring),
             normalized_change_from_original=final-a0,
             max_pose_offset=D[side]["chosen"]["maximum_offset"],robust_paths=D[side]["pareto"])
        edges+=neighboring
        for i,(a,b,cq) in enumerate(zip(old[side],B,tr)):
            b0=vals(a);q0=vals(b);r0=vals(cq)
            rows.append(dict(side=side,index=i,path=D[side]["chosen"]["id"],stage=cq["stage"],node=cq["node"],s=cq["s"],
               clearance_mm=cq["lift_m"]*1000,values_A=b0,values_B=q0,values_C_D=r0,
               pressure_only_delta=q0-b0,posture_additional_delta=r0-q0,
               formal_margin=HARD-r0,exploration_margin=TARGET-r0,
               original_body=a["pose"],actual_body=cq["pose"],forces_ground_N=cq["foot_load_N"],
               leg_angles_deg=cq["state"]["motor_angles_deg"],leg_net_Nm=cq["net_legs_Nm"],
               CoP_world_m=cq["CoP_world_m"],torque_ankle=cq["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
               named_interface_force_N=cq["installed_total_force_about_E_N"],wrench_E_Nm=cq["installed_total_moment_about_E_Nm"]))
        print("E",side,nested[side]["max_bound_e"],"audit",len(snapshot),len(wheel_ext),flush=True)
    n.tab(HERE/"A_B_C_D逐帧裕量与配载姿态差分.csv",rows)
    n.tab(HERE/"临界帧五项同帧对照.csv",extrema)
    n.tab(HERE/"全程锚点载荷接续.csv",edges)
    write("E_独立审计及临界区间.json",nested)


def accounting():
    records=logs()
    returned={(p.name.replace("返回_","调用_",1),q["call"]):q["status"]
              for p in HERE.glob("返回_*.jsonl") for q in n.readl(p)}
    assert len(records)==len(returned)
    phases=Counter(r["phase"] for r in records)
    assert len(records)<=1000 and all(phases[k]<=v for k,v in LIMIT.items())
    for r in records:
        append("合并调用账.jsonl",dict(r,status=returned[(r["file"],r["call"])]))
    return len(records),phases


def fmt(q):
    a=list(q)
    return f"{a[0]:.4f} N·m／{a[1]:.4f}°／{a[2]:.4f} N·m／{a[3]*100:.3f}%／{a[4]:.3f} kPa"


def finish():
    reg=read("执行登记与冻结模型.json")
    assert all(n.digest(Path(p))==v for p,v in reg["pinned"].items())
    e0=read("E_独立审计及临界区间.json")
    d=read("D_双侧最终路径和取舍矩阵.json")
    h=read("实体_路径变换同帧扳手和轮式定姿.json")
    used,by=accounting()
    allgoals=np.all(np.array([r["meets_exploration"] for r in e0.values()]),axis=0)
    joint=bool(all(allgoals))
    title="**同一对双侧路径取得五项联合探索目标的采样见证。**" if joint else "**两侧原硬约束接通，五项联合探索目标尚未同时达到。**"
    summary=dict(model=VERSION,hard_bilateral_pass=True,joint_goals=joint,goals_by_item=dict(zip(LABEL,allgoals)),
      exploration=TARGET,hard=HARD,by_side={side:{k:v for k,v in p.items() if k not in ("by_frame","critical_interval_checks")}
      for side,p in e0.items()},used=used,counts=dict(by),cumulative=PRIOR+used,entity="待项目负责人转发和实体回读",
      promoted_robot=0)
    write("数学阶段验收与总账.json",summary)
    entry=[
        "# O7P7-AA2 实体交接入口", "",
        f"数学交换版本 **{VERSION}**。由项目负责人转发给原 SolidWorks 对话。", "",
        "- "+link("发给SolidWorks Agent的执行提示词.md","可直接转发的执行提示词"),
        "- "+link("实体_路径变换同帧扳手和轮式定姿.json","双侧全路径、坐标变换、同帧力偶、450 mm 档位"),
        "- "+link("实体_临界帧与相邻区间.csv","优先姿态和相邻区间"),
        "- "+link("实体_差异返回结构.json","差异表及扫掠结果返回格式"),
        "- "+link("实体_逐件原值与待回读.csv","逐件原值和待回读列"),
        "- "+link("数学阶段验收与总账.json","数学路径地位及工程裕量"),
        "", "优先检查 selected 及其 frame_id。archived 保留验收基准。"
        "如原始硬件质量、轴点、传动比、效率、行程和扳手交付点发生变化，逐件报告，数学复算由项目负责人另行批准。",
    ]
    (HERE/"实体交接入口.md").write_text("\n".join(entry)+"\n",encoding="utf-8")
    lines=["# Paraxis O7P7-AA2 路径工程裕量与足踝实体可实现性联合研究专项数学结项报告","",
           "**v1.0 · 2026-12-01 · 数学部分提交三方审阅**","",title,
           "O7P7、15 kg、原布置 AA2、共同 E0 几何及接触约束均沿用签批。整机晋级 0 项。实体安装、扫掠和真实持续承载待核验。",
           "", "## 一、同一轨迹的逐层结果","",
           "表中按腿轴峰值、主动角、足踝净 Pitch、组合分面利用率、单格峰值压力依次列出。各峰值保留其所在帧的其余四项读数。",
           "", "| 承载侧 | A 原路径 | B 固定姿态配载后 | D、E 复核的选定完整路径 |",
           "|---|---|---|---|"]
    for side,k in e0.items():
        lines.append(f"| {side} | {fmt(k['max_bound_a'])} | {fmt(k['max_bound_b'])} | {fmt(k['max_bound_e'])} |")
    lines += ["","B 阶段两侧共同 E0 采用同一份新配载。用固定宽度相邻网格条带的凸组合保持每足力与力矩，"
               "条件不足的节点在 75 kPa 压力上限、内接摩擦锥及 CoP 约束下进行有限网格配载。"
               "对侧零载后，支撑足的接触合力、合矩由整机静力及质心唯一确定。配载可重分配压力，姿态和该单足合扳手决定的轴量保持原值。",
               "",
               link("A_B_C_D逐帧裕量与配载姿态差分.csv","逐帧原值、配载差分、姿态差分")+" · "+
               link("临界帧五项同帧对照.csv","同帧临界证据"),"",
               "## 二、局部姿态范围、完整接续及取舍","",
               "局部界限按归档姿态分别为 X／Y／高度 ±20／20／18 mm、Roll／Pitch／Yaw ±0.050／0.065／0.045 rad。"
               "三个同源初值、最多 42 次外层迭代。分别比较平衡目标、腿矩优先、主动角及足踝优先。"
               "运动修改在卸载末端渐进叠加，离地段按局部姿态偏差插值，保持零载接缝原构型和配载连续。",
               ""]
    for side,t0 in e0.items():
        cases=d[side]["cases"]
        lines.append(f"- {side} 侧选择 **{t0['path']}**。共保留 {sum(y['accepted'] for y in cases)} 套完整路径。"
            f"互有取舍的路径为 {'、'.join(t0['robust_paths'])}。"
            f"实用最大平移偏差 {1000*max(np.asarray(t0['max_pose_offset'])[[0,1,5]]):.3f} mm，"
            f"单角最大偏差 {np.rad2deg(max(t0['max_pose_offset'][2:5])):.3f}°。"
            f"离地接续达到 {t0['last_clearance_mm']:.3f} mm，追加区间 {len(t0['critical_interval_checks'])} 个。")
    lines += ["", "完整候选按同一节点定义列出。以下为 D 包的路径采样极值，选定路径额外经过 E 包临界区间审计。", "",
              "| 侧别和路径 | 五项路径极值 | 非支配记录 |", "|---|---|---|"]
    for side,group in d.items():
        for row in group["cases"]:
            if row["accepted"]:
                lines.append(f"| {row['id']} | {fmt(row['worst'])} | {'保留' if row['id'] in group['pareto'] else '受支配'} |")
    lines += ["", "各侧均覆盖卸载 17／33／65 点及离地至 5 mm 的 17 点，含 0.625、2.5、5 mm。"
               "接触锚点、同格牵引和相邻变化量列入数据。新增临界区间按原规则或明确标注的坐标局部中点复核。"
               "路径结论适用于已检查的准静态采样。采样进度不能代表真实时间域载荷率。",
               "", "| 探索目标 | 两侧较差值 | 双侧通过 |", "|---|---:|---|"]
    worst=np.array([r["max_bound_e"] for r in e0.values()]).max(axis=0)
    for i,label in enumerate(("腿轴 ≤10.66 N·m","主动角 ≤48°","净 Pitch ≤15.5 N·m","组合分面 ≤95%","压力 ≤75 kPa")):
        v=worst[i]
        lines.append(f"| {label} | {v*100:.4f}% | {'通过' if allgoals[i] else '未通过'} |" if i==3 else
                     f"| {label} | {v:.6f} | {'通过' if allgoals[i] else '未通过'} |")
    if not joint:
        lines += ["","局部搜索范围内尚无全目标见证。原始路径及完整取舍方案继续保留。"]
    lines += ["",link("D_双侧最终路径和取舍矩阵.json","完整路径及取舍")+" · "+
               link("E_独立审计及临界区间.json","独立配载、功率、镜像及临界区间")+" · "+
               link("全程锚点载荷接续.csv","相邻节点的接触与力矩变化"),
               "", "## 三、实体交接与停止位置","",
               f"机器可读交接包含两侧新版与归档轨迹、{len(h['critical_frames'])} 个优先帧、相邻区间、轴点、"
               "同帧支承扳手和 450 mm 的水平、20／39 mm 档位。数学已给出负载和几何输入。"
               "研究副本、安装面、双轴扫掠、轴承载荷和锁止仍等待独立 SolidWorks Agent 回读。",
               "",
               link("发给SolidWorks Agent的执行提示词.md","项目负责人转发用提示词")+" · "+link("实体交接入口.md","输入与回传入口")+" · "+
               link("实体_差异返回结构.json","实体差异登记字段"),
               "",
               f"本轮实用 **{used}／1,000** 次调用，第六轮累计 **{PRIOR+used:,}／24,000** 次。"
               f"A／B／C／D／E 分别为 **{[int(by[k]) for k in LIMIT]}** 次。"
               "原历史成果指纹已复核。数学部分在签批停点提交审核，原模型回代和实体研究分别保留证据等级。",
               "",
               link("复现说明.md","脚本与复现")+" · "+link("合并调用账.jsonl","逐次调用")+" · "+
               link("数学阶段验收与总账.json","数学关口")+" · "+link("结项文件_SHA256.json","输出指纹"),
              ]
    (HERE/REPORT).write_text("\n".join(lines)+"\n",encoding="utf-8")
    (HERE/"复现说明.md").write_text(
        "# 数学专项复现\n\n将脚本置于方案 B 的新同级研究目录，保持历史目录相对层级。\n\n"
        "```powershell\n$env:PYTHONIOENCODING='utf-8'\npython jm_core.py\npython jm_paths.py C\npython jm_paths.py D\n"
        "python jm_report.py E\npython jm_handoff.py\npython jm_report.py close\n```\n\n"
        f"Python {platform.python_version()}、NumPy {np.__version__}、SciPy {scipy.__version__}。"
        "固定源种子。外层优化、配载、失败与重试独立入账。保存原值、已验连续采样及实体交接标识。\n",encoding="utf-8")
    write("结项文件_SHA256.json",{p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"})
    assert all(Path(v).is_file() for v in re.findall(r"\]\(<([^>]+)>\)",(HERE/REPORT).read_text(encoding="utf8")))
    print("close",used,dict(by),allgoals,flush=True)


if __name__=="__main__":
    import argparse
    cli=argparse.ArgumentParser()
    cli.add_argument("phase",choices=("E","close"))
    with n.free_roll_model():
        {"E":audit,"close":finish}[cli.parse_args().phase]()

