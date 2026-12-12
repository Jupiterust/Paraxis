"""Create the signed evidence bundle and disclose numerical limits."""
import re
import csv
import platform
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from aa2_review import *

REPORT=STEM+"结项报告.md"


def link(file,label):
    return f"[{label}](<{(HERE/file).as_posix()}>)"


def compact(row):
    a=np.asarray(row["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
    facet=(POLY@a[:,:2].T/FACET).T
    motor=np.asarray(row["net_legs_Nm"])
    data=arow(row)
    data.update(facet_loading_fraction=facet,
         facet_min_slack=1.-facet.max(),facet_most_loaded=int(np.argmax(facet)%facet.shape[1]),
         facet_leg=("L","R")[np.argmax(facet)//facet.shape[1]],
         motor_axis_critical=s.AXES[int(np.argmax(abs(motor)))],
         corrected_net_load_fraction=abs(a[:,:2])/[5.,21.],
         foot_floor_mm=row["state"]["foot_lowest_mm"],
         body_pose_m_rad=row["pose"],origin_side=row["side"],stage=row["stage"],node=row["node"],s=row["s"],
         actual_lift_mm=row["lift_m"]*1.e3,zero_test=row["zero"],path=row["path_id"],
         force_error_N=row["force_error_N"],moment_error_Nm=row["moment_error_Nm"],
         source=row["source"],allocation=row.get("allocation","retained"),
         foot_coefficient_mu=.45,expected_material_cell_count=CELLS)
    return data


def check_row(raw):
    x=compact(raw)
    f=np.asarray(x["force_N"]); y=np.asarray(raw["ground_grid_N"])
    assert raw["accepted"]
    assert np.min(y[:,2])>=-1.e-7 and max(y[:,2])*40.<=80.000001
    assert np.min(np.ravel(raw["state"]["W_A_floor_mm"]))>.05-1.e-7
    assert np.max(abs(f.sum(axis=0)-[0.,0.,147.15]))<=1.e-5
    assert x["force_error_N"]<=1.e-5 and x["moment_error_Nm"]<=1.e-6
    assert x["residuals"]["old_virtual_work_Nm"]<1.e-6
    eps=x["residuals"]["added_virtual_work"]
    assert max(eps["motor_error_Nm"],eps["ankle_axis_error_Nm"])<1.e-6
    assert x["peak_leg_Nm"]<=11.1600001 and abs(np.asarray(x["active_angles_deg"])).max()<=49.0000001
    assert abs(np.asarray(x["theta_phi_deg"])[...,0]-90.).max()<=10.0000001
    assert abs(np.asarray(x["signed_ankle_Roll_Pitch_Yaw_Nm"])[:,1]).max()<=16.0000001
    assert x["facet_min_slack"]>=-1.e-7
    assert x["min_margins"]["CoP_mm"]>=-1.e-7 and x["min_margins"]["friction"]>=-1.e-7
    if raw["zero"]:
        k=u.support(raw["side"])
        assert abs(f[1-k]).max()<=1.e-5 and abs(y[(1-k)*CELLS:(2-k)*CELLS]).max()<=1.e-5
        assert abs(f[k,2]-TOTAL)<=1.e-5
        assert raw["CoP_world_m"][1-k] is None
    x["mirrored_common_ankle_signs"]=rm.SIGN3
    return x


def intervals(seq):
    out=[]
    for a,b in zip(seq,seq[1:]):
        d=rc.comparator(a,b)
        p=np.asarray(b["pose"])-a["pose"]
        out.append(dict(side=b["side"],path=b["path_id"],stage_from=a["stage"],stage_to=b["stage"],i=a["node"],j=b["node"],
               s0=a["s"],s1=b["s"],lift_from_mm=a["lift_m"]*1000,lift_to_mm=b["lift_m"]*1000,
               source_join="E1 seam" if a["stage"]=="C33" and a["zero"] and b["lift_m"]>0 else "within leg mode",
               apparent_phase_step=0. if a["lift_m"]==0 and b["lift_m"]>0 else b["s"]-a["s"],
               body_xyz_rad_change=p,opposite_normal_delta_N=d["world_forces_delta_N"][1-u.support(b["side"]),2],**d))
    return out


def summarize(raw,tab,edges):
    minima={}
    mappings=dict(leg="continuous_motor_Nm",angle="active49_deg",theta="theta_deg",pitch="foot_Pitch_Nm",
                  pressure="pressure_kPa",CoP="CoP_mm",friction="friction",travel="ankle_travel_deg",
                  linkclear="wheel_off_mm",geometry_closure="closure_mm")
    for scope in ("unload","lift","total"):
        fs=[r for r in tab if scope=="total" or (scope=="unload" and r["actual_lift_mm"]==0.) or
            (scope=="lift" and (r["actual_lift_mm"]>0. or r["zero_test"]))]
        if not fs:
            continue
        row={cat:min(fs,key=lambda t:t["min_margins"][k]) for cat,k in mappings.items()}
        row["facet"]=min(fs,key=lambda t:t["facet_min_slack"])
        row["ankle_Roll"]=max(fs,key=lambda t:abs(np.asarray(t["signed_ankle_Roll_Pitch_Yaw_Nm"])[:,0]).max())
        row["Yaw"]=max(fs,key=lambda t:abs(np.asarray(t["signed_ankle_Roll_Pitch_Yaw_Nm"])[:,2]).max())
        minima[scope]={f:dict(station=[v["stage"],v["node"],v["s"]],**v) for f,v in row.items()}
    b=raw[0]
    y=np.array([r["state"]["ankle_intrinsic_deg"] for r in raw])
    return dict(critical=minima,force_error_max_N=max(v["force_error_N"] for v in tab),
                moment_error_max_Nm=max(v["moment_error_Nm"] for v in tab),
                min_hardware_kg=min(v["mass_kg"] for v in tab),
                max_leg_extra_gravity_error_Nm=max(v["residuals"]["added_virtual_work"]["motor_error_Nm"] for v in tab),
                max_ankle_extra_gravity_error_Nm=max(v["residuals"]["added_virtual_work"]["ankle_axis_error_Nm"] for v in tab),
                max_cell_change_N=max((v["max_cell_force_delta_N"] for v in edges),default=0.),
                max_foot_resultant_change_N=max((v["peak_foot_delta_N"] for v in edges),default=0.),
                max_load_reversal_N=max(0.,max((v["opposite_normal_delta_N"] for v in edges),default=0.)),
                foot_range_min_deg=y.min(axis=0),foot_range_max_deg=y.max(axis=0),
                final_lowest_free_foot_mm=raw[-1]["lift_m"]*1000)


def plot(selected):
    fig,ax=plt.subplots(2,2,figsize=(11,7),layout="constrained")
    titles=[("Foot normal force","N"),("Max per-leg actuator torque","N m"),("Signed ankle Pitch","N m"),
            ("Unloaded foot clearance","mm")]
    for i,(side,raw) in enumerate(selected.items()):
        color=("#246F9C","#BE6935")[i]
        sup=u.support(side)
        grid=[r["s"]+float(r["lift_m"]>0.) for r in raw]
        gr=np.asarray([r["foot_load_N"] for r in raw])
        axle=np.asarray([r["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"] for r in raw])
        ax[0,0].plot(grid,gr[:,sup,2],color=color,label=f"{side} support")
        ax[0,0].plot(grid,gr[:,1-sup,2],color=color,ls=":",label=f"{side} unloading")
        ax[0,1].plot(grid,[r["peak_Nm"] for r in raw],color=color,label=f"{side} path")
        ax[1,0].plot(grid,axle[:,sup,1],color=color,label=f"{side} stance")
        ax[1,0].plot(grid,axle[:,1-sup,1],color=color,ls=":",label=f"{side} free")
        ax[1,1].plot(grid,[r["lift_m"]*1000 for r in raw],color=color,label=f"{side} path")
    for i,axis in enumerate(ax.ravel()):
        axis.set(title=titles[i][0],ylabel=titles[i][1],xlabel="Dimensionless progress")
        axis.axvline(1.,color="#888888",lw=.8,ls="--")
        axis.grid(alpha=.24)
        axis.legend(fontsize=7,loc="best")
    ax[0,1].axhline(11.16,color="#555555",lw=.8,ls="--")
    ax[1,0].axhline(-16.,color="#555555",lw=.8,ls="--")
    fig.suptitle("O7P7 with frozen AA2 hardware | bilateral quasi-static continuity")
    fig.savefig(HERE/"AA2双侧卸载接续与力矩曲线.png",dpi=160)
    plt.close(fig)


def join_ledger():
    a=logs()
    returns={(p.name.replace("返回_","调用_",1),x["call"]):x["status"]
             for p in HERE.glob("返回_*.jsonl") for x in n.readl(p)}
    b=[dict(row,status=returns.get((row["file"],row["call"]),"started_without_return")) for row in a]
    assert len(returns)==len(b)
    count=Counter(q["package"] for q in b)
    assert all(count[k]<=v for k,v in PHASES.items()) and len(b)<=1000
    for q in b:
        stream("逐次求解合并账.jsonl",q)
    return count,len(b)


def text(B,C,D,summary,book,all_count,independent,manifest):
    certified=all(q["B17"] and q["C33"] and q["C65"] and q["lift_5mm"] and q["D_independent"] for q in summary.values())
    first=("**原布置 AA2 在指定模型与采样精度下取得双侧准静态接续见证。**"
           if certified else "**按两侧分别保留已验证前缀。**")
    lines=[
        "# Paraxis O7P7 原布置 AA2 双侧连续卸载与 5 mm 离地接续专项结项报告","",
        "**v1.0 · 2026-12-01 · 提交三方审核**","",
        first+"两侧共用同一份 800 mm 水平 E0 与逐格配载。维持原 O7P7、冻结的 AA2 质量分布和原轴序。整机晋级 0 项。","",
        "## 一、关口验收","",
        "| 承载侧 | 共同 E0 | 17 节点触地零载 | 33 点及额外区间中点 | 5 mm 短段 | 独立临界帧 |",
        "|---|---|---|---|---|---|"
    ]
    for side,p in summary.items():
        j=C[side];b=B[side];dd=D[side]
        lines.append(f"| {side} | 通过 | {'通过' if p['B17'] else '未通过'}到第 {b['status']['last_node']} 节点 | "
            f"{j.get('n33',0)} 个主及插入点，额外 {j.get('n65_extra',0)} 点 | "
            f"{j['last_verified_lift_mm']:.3f} mm，含 {j.get('extra_lift_sampled',0)} 个额外内点 | "
            f"{sum(a['pass_check'] for a in dd['critical_checks'])}／{len(dd['critical_checks'])} |")
    lines+=["","E0 每足 **73.575 N**，八轴峰值 **4.745383 N·m**。触地末帧独承 **147.15 N**，"
              "卸载足仍触地、逐格反力为零，CoP 无定义。5 mm 短段从各自的第 32 节点原位姿及原配载起步，"
              "自由足保持平放沿世界 +Z 运动。0.625 mm 处及指定的其他内点均显式覆盖。",
            "",
            "沿原理想轨迹的位姿结点向内缩 AA2 触地端点平滑变形，在一个连续角度坐标图内用 PCHIP 插值。"
            "17 原节点作为 33 点网格的偶数节点，姿态和逐格配载完全保留。"
            "路径内按共同格编号插值，只对竖向力施加双足各自零和的质心力矩修正。"
            "离地短段使用分段线性机身插值，按同一接触规则重建区间点。主网格及临界重建均保持姿态、反力和质量同帧。",
            "",
            f"新增奇数中点单独用另一 HiGHS 求解基复配，**{sum(q['accepted'] for q in independent)}／{len(independent)}** 通过。"
            "卸载最大采样间隔为进度 1／64，离地最大采样间隔为 0.3125 mm。"
            "采样间隔内的裕量仍受离散复核精度影响。进度参数不用于推断载荷变化率。",
            "",
            link("路径验收矩阵.csv","按侧和阶段的通过矩阵")+" · "+link("全程同帧姿态角度力矩与接触.csv","全程有符号同帧数据")+" · "+
            link("参数、节点映射与逐格载荷索引.json","采样映射、逐格力与支链反作用"),
            "",
            "## 二、全程最小裕量",
            "",
            "| 承载侧 | 腿轴峰值／余量 N·m | 49° 最小角度余量 ° | 净 Pitch 余量 N·m | 最紧组合分面余量 | 最小 CoP 超出 5 mm 留边 | 压力余量 kPa |",
            "|---|---:|---:|---:|---:|---:|---:|"]
    for side,p in summary.items():
        g=p["results"]["critical"]["total"];m=lambda x,k:g[x]["min_margins"][k]
        lines.append(f"| {side} | {g['leg']['peak_leg_Nm']:.6f}／{m('leg','continuous_motor_Nm'):.6f} | "
            f"{m('angle','active49_deg'):.6f} | {m('pitch','foot_Pitch_Nm'):.6f} | "
            f"{100.*g['facet']['facet_min_slack']:.4f}% | {m('CoP','CoP_mm'):.3f} mm | "
            f"{max(0.,m('pressure','pressure_kPa')):.4f} |")
    for side,p in summary.items():
        r=p["results"]; g=r["critical"]["total"]; tail=g["leg"]
        lines.append("")
        lines.append(f"{side} 侧腿矩临界轴 **{tail['motor_axis_critical']}**，位于 {tail['stage']} 节点 {tail['node']}。"
            f"单格力最大相邻变化 **{r['max_cell_change_N']:.4f} N**，单足合力分量最大相邻变化 **{r['max_foot_resultant_change_N']:.4f} N**。"
            f"卸载足法向力最大相邻回增 **{r['max_load_reversal_N']:.6f} N**。")
    lines += ["","压力最小余量对应共用 E0 或其它记录的当前载荷分配。"
         "主动角、净 Pitch 及组合容量分面均以全精度复核。"
         "额外部件重力与安装反作用在各帧通过有限差分虚功核查；D 包另做镜像符号和原配载、替代配载对照。"
         "八轴、足踝、压力和 CoP 的极值来自不同帧，按同帧逐项列证。",
         "",
         link("逐区间相邻变化与分支回读.csv","区间、轴展开和载荷变化")+" · "+
         link("临界帧和分段最小裕量.csv","各段控制约束及同帧反力")+" · "+
         link("D_独立端点临界帧与失败区间.json","独立复核与镜像")+" · "+
         link("AA2双侧卸载接续与力矩曲线.png","接续曲线"),
         "",
         "## 三、证据等级与停点","",
         "结论使用概念 AA2 的双向静态输出约束。电机端保持需求按归档减速比与效率换算，实际持续输出、热能力、轴承及支座、"
         "机身安装空间、硬件行程及带时间的动态运动仍待验证。"
         "本批验证覆盖双足站立到零载和短段抬脚，研究停止于专项审核。",
         "",
         f"本专项实用 **{all_count}／1,000** 次，第六轮累计 **{PRIOR+all_count:,}／24,000** 次。"
         f"A／B／C／D 分别 **{book['A']}／{book['B']}／{book['C']}／{book['D']}** 次。"
         "代数重建及固定证书验证与实际数值求解分开登记。"
         f"签批与前序三份清单共 {manifest['source_archives']} 个归档文件的内容指纹已核验。",
         "",
         link("专项总账与验收.json","总账和最终验收")+" · "+link("逐次求解合并账.jsonl","逐次调用")+" · "+
         link("执行登记与输入指纹.json","签批及输入指纹")+" · "+link("复现说明.md","复现")+" · "+
         link("结项文件_SHA256.json","输出清单")]
    (HERE/REPORT).write_text("\n".join(lines)+"\n",encoding="utf-8")


def main():
    manifest=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(path))==sha for path,sha in manifest["source_fingerprints"].items())
    A=read("A_唯一E0及双侧端点复现.json")
    B=read("B_双侧选定路径及17点验收.json")
    C=read("C_双侧加密与短段验收.json")
    D=read("D_独立端点临界帧与失败区间.json")
    independent=read("C_32个新增中点独立配载.json")
    ledger,number=join_ledger()
    summaries={}; selected={}; rows=[];edges=[];index={}; peaks=[]
    for side in SIDES:
        path=dense_source(side,B,C)
        raw=chron(path)
        selected[side]=raw
        assert raw[0]["ground_grid_N"]==A["E0"]["ground_grid_N"]
        assert raw[0]["pose"]==A["E0"]["pose"]
        if C[side]["pass33"]:
            for i in range(17):
                assert path["dense"]["knots"][i*2]["ground_grid_N"]==path["base"]["knots"][i]["ground_grid_N"]
        if C[side]["lift_pass"]:
            q=path["lift"]
            assert abs(q["chain"][-1]["lift_m"]-.005)<1.e-12
            assert abs(q["chain"][1]["lift_m"]-.000625)<1.e-12
            assert q["chain"][0]["pose"]==path["dense"]["knots"][32]["pose"]
            assert q["chain"][0]["ground_grid_N"]==path["dense"]["knots"][32]["ground_grid_N"]
        result=[check_row(q) for q in raw]
        seq=intervals(raw)
        m=summarize(raw,result,seq)
        rows+=result
        edges+=seq
        for phase,phase_items in m["critical"].items():
            peaks.extend(dict(phase=phase,metric=key,**value) for key,value in phase_items.items())
        s0=dict(side=side,B17=B[side]["status"]["pass17"],C33=C[side]["pass33"],C65=C[side]["extra_pass"],
                lift_5mm=C[side]["lift_pass"],D_independent=D[side]["qualified"] and
                sum(x["accepted"] for x in independent if x["side"]==side)==16,
                progress_B17=B[side]["status"]["last_node"],remaining_at_b17_N=B[side]["status"]["remaining_unload_N"],
                last_verified_lift_mm=C[side]["last_verified_lift_mm"],results=m)
        summaries[side]=s0
        ident=B[side]["plan"]["id"]
        index[side]=dict(id=ident,
                 node_B_to_C={str(i):2*i for i in range(17)},
                 knots=B[side]["plan"],
                 source_file_keys=[ident+"_17节点与区间.json",ident+"_33及65点独立重建.json",
                                   ident+"_离地短段逐案.json"],
                 C_additional="all 32 gaps; no modification to original 33",
                 grounded_solver="fixed full AA2 model and consistent anchor loads",
                 clearance_m=[0.,.000625,.00125,.001875,.0025,.003125,.00375,.004375,.005],
                 reference_pressure="ground_grid_N per frame; same foot-local identifiers across motions",
                 pressure_indices=dict(L=[0,719],R=[720,1439],x_major_y_minor=True,local_grid_m=rm.D.mask_grid("original")[0]))
    n.tab(HERE/"路径验收矩阵.csv",[{k:v for k,v in r.items() if k!="results"} for r in summaries.values()])
    n.tab(HERE/"全程同帧姿态角度力矩与接触.csv",rows)
    n.tab(HERE/"逐区间相邻变化与分支回读.csv",edges)
    n.tab(HERE/"临界帧和分段最小裕量.csv",peaks)
    write("参数、节点映射与逐格载荷索引.json",index)
    certified=all(all(q[i] for i in ("B17","C33","C65","lift_5mm","D_independent")) for q in summaries.values())
    write("专项总账与验收.json",dict(
        dual_quasi_static_cert=certified,summary=summaries,used=number,prior=PRIOR,cumulative=PRIOR+number,
        counts=dict(ledger),budgets=PHASES,robot_promoted=0,reference_hardware="AA2 archival fixed",
        consumption="unconsumed package budgets left unchanged",history_checks=manifest["source_fingerprints"]))
    (HERE/"复现说明.md").write_text(
        "# AA2 双侧路径原布置复现\n\n将脚本放在方案 B 的全新同级输出目录，并保留历史输入的相对路径。"
        "以下各阶段仅读原归档，调用前记账。已经生成的分包结果可直接重用。\n\n"
        "```powershell\n$env:PYTHONIOENCODING='utf-8'\npython aa2_model.py\npython aa2_unload.py\n"
        "python aa2_dense.py\npython aa2_review.py\npython aa2_midcheck.py\npython aa2_report.py\n```\n\n"
        f"Python {platform.python_version()}、SciPy {scipy.__version__}、NumPy {np.__version__}。"
        "轴闭合沿用解析分支，固定证书以代数重建和独立有限差分核查。压力 LP 的失败和备选求解基单独收录。\n",
        encoding="utf-8")
    plot(selected)
    text(B,C,D,summaries,ledger,number,independent,manifest)
    write("结项文件_SHA256.json",{p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"})
    assert all(Path(k).is_file() for k in re.findall(r"\]\(<([^>]+)>\)",(HERE/REPORT).read_text(encoding="utf-8")))
    print("certified",certified,"calls",number,dict(ledger),"frames",len(rows),"intervals",len(edges),flush=True)


if __name__=="__main__":
    main()

