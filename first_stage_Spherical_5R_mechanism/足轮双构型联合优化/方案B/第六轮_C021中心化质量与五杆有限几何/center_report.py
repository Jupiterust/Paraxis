"""Final tables, visual comparisons, conservation checks and archive manifest."""
from itertools import chain
from importlib.metadata import version
from center_core import *
from center_select import best_cases,data,margins
from center_verify import value

REPORT="Paraxis_中心化质量布局下C021下部五杆有限几何对照结项报告.md"


def lk(label,path):
    return f"[{label}](<{(HERE/path).resolve().as_posix()}>)"


def num(x,digits=3):
    return "—" if x is None else f"{x:.{digits}f}"


def front(reverified,cfgs,wheel):
    usable=[]
    for item in reverified:
        base=cfgs[item["id"]]
        if not base["neutral"]["accepted"] or not all(x in item and item[x]["worse"] is not None for x in ("remaining","ground","air")):
            continue
        arr=[item["ground"]["proof_"+side]["fit"] for side in ("R","L")]
        ng=[x["margins"] for x in arr]
        pitch=max(np.max(abs(np.asarray(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1])) for x in arr)
        active=min(x["active_deg"] for x in ng); theta=min(x["theta_deg"] for x in ng)
        rows=dict(id=item["id"],args=base["dimension_mm"],OD_historical_warning=base["rot_bound_warning"],
                  E0_motor_Nm=base["neutral"]["peak_Nm"],leftovers_N=item["remaining"]["worse"],
                  touch_motor_Nm=item["ground"]["worse"],raised_motor_Nm=item["air"]["worse"],
                  ground_pitch_Nm=pitch,ground_range_deg=active,ground_theta_deg=theta,
                  cop_margin_mm=min(x["CoP_mm"] for x in ng),pressure_margin_kPa=min(x["pressure_kPa"] for x in ng),
                  ground_friction_margin=min(x["friction"] for x in ng),
                  终点_grade=max((z["grade"] for z in wheel if z["id"]==item["id"] and "grade" in z),default=None))
        metric=[rows[k] for k in ("leftovers_N","touch_motor_Nm","raised_motor_Nm","ground_pitch_Nm")]
        metric += [-rows[k] for k in ("cop_margin_mm","pressure_margin_kPa","ground_range_deg","ground_theta_deg","ground_friction_margin")]
        usable.append((rows,metric))
    points=np.array([metric for _,metric in usable])
    tol=1e-6
    finalist=[]
    for i,(r,_) in enumerate(usable):
        f=not any(np.all(points<=points[i]+tol,axis=1)&np.any(points<points[i]-tol,axis=1))
        r["pareto"]=f
        finalist.append(r)
    tab("同工况双侧独立Pareto与尺寸.csv",finalist)
    return finalist


def all_geometries(variants):
    out=[]
    for key,t in variants.items():
        v=t["neutral"]
        md=v.get("mass_model",{})
        if md:
            assert abs(md["fixed_body_com_y_m"])<1.e-10
        di=t["dimension_mm"]
        pose=v.get("geometry",{})
        xyz=pose.get("centers_C_D_P_E_W_A_m")
        out.append(dict(id=key,mods=t["config"]["modifications"],
                        **di,
                        CE_mm=di["CP"]+di["PE"],CP_CE=di["CP"]/(di["CP"]+di["PE"]),
                        standing_ok=v["accepted"],standing_code=v["status"],standing_motor_Nm=v.get("peak_Nm"),
                        standing_active_deg=v.get("margins",{}).get("active_deg"),
                        rod_mass_both_kg=md.get("rod_weights_both_kg"),chassis_leftover_kg=md.get("remaining_chassis_kg"),
                        chassis_redistribution_kg=md.get("chassis_redistribution_kg"),CoM_m=md.get("cg_m"),
                        W_ground_m=[x[4] for x in xyz] if xyz else None,A_ground_m=[x[5] for x in xyz] if xyz else None,
                        E0_RollPitchYaw=f_n(v,"ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"),
                        nominal_lower_closure=v.get("geometry_invariants"),count_E1=t["n_endpoint_results"],
                        count_E1_pass=t["n_valid_results"],OD_below_historical_screening=t["rot_bound_warning"]))
    tab("全几何参数与中立质量清单.csv",out)
    return out


def f_n(a,k):
    return a.get(k)


def wheel_summary(wheel):
    srows=[]
    for r in wheel:
        if "support" not in r:
            srows.append(dict(geometry=r["id"],wheel_450_status=r["status"]))
            continue
        f=r["support"];g=r["proxy"]
        f_aux=f.get("aux_force_per_side_N")
        srows.append(dict(geometry=r["id"],root=r["wheel_root"],mode=r["mode"],wheel_450_status=r["status"],eq=r["equilibrium_450"],
                     safe_20_39_grade=r["grade"],sole_each_mm=g["sole_mm"],sole_min_mm=r["ground_minimum_mm"],
                     plate_wheel_min_mm=g["min_sole_proxy_mm"],proven_proxy_bound_mm=min(np.ravel(g["sole_wheel_lower_each"])),
                     aux_each_N=np.asarray(f_aux)[:,2] if f_aux is not None else None,
                     primary_leg_peak_Nm=f.get("peak_Nm"),wheel_traction_Nm=f.get("W_drive_out_Nm"),
                     active_margin_deg=f.get("angle_deg"),wheel_gap_mm=f.get("wheel_gap_mm"),
                     component_proxy=g["worst_named_proxy"],two_D=g["legacy_2d_proxies_mm"]))
    tab("800_450端点与收纳兼容矩阵.csv",srows)
    return srows


def build_metrics(states,ver):
    ls=[]
    for v in ver:
        for e in ("remaining","ground","air"):
            if e not in v:continue
            row=v[e]
            for side in ("R","L"):
                if row["proof_"+side] is None:continue
                a=row["proof_"+side];b=a["fit"];g=b["geometry"]
                ls.append(dict(geometry=v["id"],event=e,support=side,independent_source=a["method"],
                               pose=a["pose"],foot_loaded_N=b["foot_load_N"],unload_N=b["unload_normal_N"],motor_peak_Nm=b["peak_Nm"],
                               critical_motor=b["critical_axis"],eight_motors_Nm=b["torques_Nm"],
                               foot_on_CPE_force_N=b["foot_on_CPE_force_at_E_N"],axis_on_foot_Nm=b["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                               opposite_CPE_axis_reaction_Nm=b["reaction_on_CPE_at_axes_Nm"],foot_axis_centers_m=g["ankle_origins_m"],
                               foot_axis_directions=g["ankle_axes_world"],pressure_kPa=b["peak_pressure_kPa"],areas_mm2=b["active_pressure_area_mm2"],
                               CoP_world_m=b["CoP_world_m"],friction=b["max_friction_utilization"],full_margin=b["margins"],
                               W_A_inertial_m=[x[4:] for x in g["centers_C_D_P_E_W_A_m"]],
                               W_DP_proxy_mm=g["W_DP_proxy_mm"],other_geometry_proxy_mm=g["other_legacy_projection_mm"],
                               theta_phi_deg=g["theta_phi_deg"],motor_angles_deg=g["motor_angles_deg"],ankle_closure_mm=g["ankle_closure_mm"],
                               cog_m=b["cg_m"],reservation_desk=b["mass_model"]["remaining_chassis_kg"],virtual_work_Nm=a["power_balance"]["combined_peak_error_Nm"]))
    tab("左右单足同帧载荷与裕量.csv",ls)
    return ls


def plot_result(v,cent,wd):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    H=[q["id"] for q in v]
    aliases={"组合1":"Combined 1","组合2":"Combined 2"}
    labels=[aliases.get(name,name) for name in H]
    A=[q.get("remaining",{}).get("worse") for q in v]
    B=[q.get("ground",{}).get("worse") for q in v]
    C=[q.get("air",{}).get("worse") for q in v]
    fig,(ax0,ax1)=plt.subplots(2,1,figsize=(11,7),sharex=True,layout="constrained")
    x=np.arange(len(H))
    ax0.bar(x,[a if a is not None else np.nan for a in A],color=["#287977" if a is not None and a<=1e-5 else "#496895" for a in A])
    ax0.set(ylabel="Worse-side remaining load (N)",title="C021 centered mass: 15 kg, 11.16 N·m")
    for p,c in enumerate(A):
        if c is not None:ax0.text(p,c+.055,f"{c:.2f}",ha="center",fontsize=8)
    ax1.plot(x,[b if b is not None else np.nan for b in B],color="#526e99",marker="o",label="Zero-load touch")
    ax1.plot(x,[c if c is not None else np.nan for c in C],color="#ab6b45",marker="s",label="5 mm lifted")
    ax1.axhline(CAP,color="#ab333b",ls="--",lw=1.,label="Continuous reference")
    ax1.set(ylabel="Worse-side motor peak (N·m)",xticks=x,xticklabels=labels)
    ax1.grid(axis="y",alpha=.2)
    ax1.legend(ncol=3,fontsize=8)
    fig.savefig(HERE/"五杆尺寸与较差侧卸载.png",dpi=170)
    plt.close(fig)

    fig,ax=plt.subplots(figsize=(9,4.2),layout="constrained")
    q=[r for r in wd if r.get("mode") in ("horizontal_plate","joint_proxy_park")]
    if q:
        pp=np.arange(len(q))
        ax.bar(pp,[r["sole_min_mm"] for r in q],color="#577ea3",label="Sole to floor")
        ax.scatter(pp,[r["plate_wheel_min_mm"] for r in q],color="#a85f38",s=45,label="Sole/wheel signed proxy",zorder=4)
        ax.axhline(20,color="#4c7266",ls="--",lw=1,label="20 mm clearance")
        ax.axhline(39,color="#596d86",ls=":",lw=1,label="39 mm stretch")
        ax.axhline(0,color="#353b45",lw=1)
        ax.set_xticks(pp,[aliases.get(r["geometry"],r["geometry"])+"\n"+("level" if r["mode"]=="horizontal_plate" else "held pitch") for r in q])
    ax.set(ylabel="Distance (mm)",title="450 mm four-wheel endpoints")
    ax.legend(fontsize=8,ncol=2)
    fig.savefig(HERE/"轮式端点脚掌和轮组净空.png",dpi=170)
    plt.close(fig)




def main():
    reg=read("执行登记与输入指纹.json")
    assert all(n.digest(Path(k))==v for k,v in reg["input_hashes"].items())
    prior=n.read_json(PR/"结项文件_SHA256.json")
    assert all(n.digest(PR/k)==v for k,v in prior.items())
    replay=read("A关口成对回归.json");assert replay["passed"]
    variants=best_cases(data())
    assert 11<=len(variants)<=13
    calc=read("双侧独立复核汇总.json")
    checks=calc["comparison"]
    wx=n.readl(HERE/"D轮式兼容逐案.jsonl")
    mods=read("B组合选择登记.json")["chosen"]
    cent=n.readl(HERE/"C质量位移同姿态.jsonl")
    nonlinear=n.readl(HERE/"C质量位移后重选.jsonl")
    supplemental=read("C重选镜像补证.json")
    if supplemental:
        nonlinear=nonlinear+supplemental
    bill=calls();blocked=Counter(x["package"] for x in bill)
    assert len(bill)<=1200 and all(blocked[b]<=BUDGET[b] for b in BUDGET)
    for block,maximal in FIXED_VARIANT_LIMITS.items():
        bound=Counter(x["variant"] for x in bill if x["package"]==block)
        assert all(maxi<=maximal for maxi in bound.values())
    for f in {x["source"] for x in bill}:
        rows=[r["call"] for r in bill if r["source"]==f]
        assert rows==list(range(1,len(rows)+1))
    for i,tx in enumerate(bill,1):
        emit("合并调用账.jsonl",dict(specialty_call=i,cumulative_R6=i+OLD,**tx))
    b=all_geometries(variants)
    wt=wheel_summary(wx)
    E0map={x["id"]:x for x in b}
    for x in wt:
        st0=E0map[x["geometry"]]
        x.update(E0_valid=st0["standing_ok"],E0_peak_Nm=st0["standing_motor_Nm"])
    tab("统一兼容判定.csv",wt)
    ls=build_metrics(variants,checks)
    f=front(checks,variants,wx)
    pf=[x for x in f if x["pareto"]]
    errs=[x for x in data() if x["phase"]=="E1" and not x["record"]["accepted"]]
    tab("失配与局部搜索终止索引.csv",[
          dict(variant=r["name"],support=r["support"],phase=r["event"],status=r["record"]["status"],
               pose=r["pose"],trial=r["trial"],outer_status=(r["outer"] or {}).get("status"),
               outer_msg=(r["outer"] or {}).get("message")) for r in errs])
    plot_result(checks,cent,wt)
    results=dict(total_calls=len(bill),R6_cumulative=OLD+len(bill),budgets=blocked,
            verified_input_hashes=reg["input_hashes"],history_files_verified=len(prior),
            number_of_geometries=len(variants),number_of_combos=len(mods),whole_robot_promoted=0,
            pose_proof_count=len(ls),pareto_count=len(pf),pareto_ids=[x["id"] for x in pf],
            formal_ground_models=[x["id"] for x in f if x["touch_motor_Nm"]<=CAP+1e-7],
            formal_lift_models=[x["id"] for x in f if x["raised_motor_Nm"]<=CAP+1e-7],
            checked_wheel_geometry=[r["geometry"] for r in dedup_key(wt,"geometry")],
            inputs_and_runtime="See locked input hashes and software versions",
            versions={k:version(k) for k in ("numpy","scipy","matplotlib")},python_version=sys.version.split()[0],
            terminal_scope="isolated endpoint comparisons only; whole-system promotion gate remains unchanged")
    dump("验收与追溯.json",results)
    render(replay,variants,checks,f,wx,wt,cent,nonlinear,bill,results,mods)
    (HERE/"复现说明.md").write_text("""# 复现说明

在方案 B 下新建独立研究目录，并保留同级只读依赖及签批文件。设置 OPENBLAS_NUM_THREADS=1 和 OMP_NUM_THREADS=1。用 Python UTF-8 模式，版本记录在《验收与追溯.json》。

依次执行 center_core.register()、center_replay.py、center_search.py single、center_select.py combine、center_search.py combo、center_select.py detailed。再执行 center_centroid.py fixed、center_centroid.py reselect、center_centroid_check.py、center_wheel.py、center_wheel_grade.py、center_verify.py、center_report.py。读档与绘图单列，不调用求解器。姿态、闭环根、输入哈希与角色定义由执行登记锁定。单变量比较与组合记录使用同一压力和足踝回传模型。

出具报告可用保存的逐案文件和分包调用账运行 center_report.py。程序使用排他的输出方式，请在独立工作副本复算。所有新增求解须计入其适用的调用账。
""",encoding="utf-8")
    manifest={p.name:n.digest(p) for p in HERE.iterdir() if p.is_file() and p.name!="结项文件_SHA256.json"}
    dump("结项文件_SHA256.json",manifest)
    print(len(variants),"geometries;",str(blocked),len(bill),"calls;",len(manifest),"artifacts",flush=True)


def dedup_key(rows,key):
    return list({q[key]:q for q in rows}.values())


def render(replay,variants,checked,f,wx,wt,cent,nonlinear,bill,r,mods):
    replay_ref={z["case"]:z for z in replay["cases"]}
    ref=next(q for q in checked if q["id"]=="C021")
    paired=[q for q in checked if all(x in q and q[x]["worse"] is not None for x in ("remaining","ground","air"))]
    best=min(paired,key=lambda q:(round(q["remaining"]["worse"],6),q["ground"]["worse"],q["air"]["worse"]))
    f_best=next(t for t in f if t["id"]==best["id"])
    wheel_ind=n.readl(HERE/"D轮式独立复核.jsonl")
    turn_grades=read("D分级收纳最低采样角与配载.json")
    assert len(turn_grades)==6 and all(x["result"]["accepted"] for x in turn_grades)
    valid_wheel={r["id"] for r in wx if r.get("grade",0)>=20 and any(
        z["id"]==r["id"] and z["wheel_root"]==r["wheel_root"] and z["mode"]==r["mode"] and z["result"]["accepted"]
        for z in wheel_ind)}
    x0=ref["remaining"]["worse"]; x1=best["remaining"]["worse"]
    recommendation=f"**{best['id']}** 是已查同预算几何中的较差侧余载首选。"
    if best["id"]=="C021":recommendation="本轮没有取得优于原 C021 的较差侧余载组合，原尺寸继续作为当前参考。"
    formal=[t for t in f if t["id"] in r["formal_ground_models"] and t["id"] in r["formal_lift_models"]]
    closer=[q for q in paired if q["id"]!="C021" and len(variants[q["id"]]["config"]["modifications"])==1]
    top_single=min(closer,key=lambda q:(q["remaining"]["worse"],q["ground"]["worse"]),default=None)
    motor_center=read("CAD电机中心映射.json")["motors"]
    y=[q["relative_to_O_mm"][1] for q in motor_center if q["instance"].startswith("L.")]
    mm=replay_ref["E0"]["pair"]["center"]["outcome"]["mass_model"]
    wres=[z for z in wx if z.get("equilibrium_450")]
    wgrade=max((z.get("grade",0) for z in wx),default=0)
    mirror=max((abs(k["geometry"]["active_after_LR_and_group_exchange_deg"]) for k in read("双侧独立复核汇总.json")["mirror"]),default=0.)
    txt=f"""# Paraxis 中心化质量布局下的 C021 下部五杆有限几何对照结项报告

**v1.0 · 2026-12-01 · 提交三方联合审核**

{recommendation} 较差侧最低已知余载从 C021 的 **{x0:.3f} N** 到 **{x1:.3f} N**。该几何的触地零载及 5 mm 离地的八轴峰值较差值分别为 **{best['ground']['worse']:.3f} N·m** 和 **{best['air']['worse']:.3f} N·m**。共有 **{len(formal)}** 套几何在两个端点均满足 11.16 N·m 数学持续参考。结果止于端点，整机维持 **0 晋级**。

## A. 新旧质量模型与坐标回归

从现有 SolidWorks 归档读取电机局部几何中心及原装配变换。输出安装面与几何中心沿轴相差 20 mm，按各实例安装方向恢复符号。左腿四电机相对球心的横向位置约为 **{', '.join(num(z) for z in y)} mm**。右腿沿机身对称面镜像，并按各关节号和同侧 O 存档。八台各 0.780 kg，CAD 密度返回值仅用于来源对照。

居中的电机偏置成对抵消。电池取 6S1P、5300 mAh、0.650 kg，放在原机身余量的 (0,0,75) mm 参考点。原 C021 剩余机身约 4.509 kg，拆账后为 **{mm['remaining_chassis_kg']:.3f} kg**，总质量 **{mm['total_kg']:.3f} kg**。同帧总一阶质量矩变化最大 **{max(abs(np.asarray(q['diff']['first_moment_delta_kgm'])).max() for q in replay['cases']):.2e} kg·m**。该布局保持固定机身合成质心 y=0。旧 780 g 实际附件口径仍沿用前序项目记录。关节电机手册中的旧整模块质量另有说明，当前按签批质量基准。腿部力矩始终采用法兰输出侧，CAN 指令使用电机轴侧单位。

| 归档体态 | 八轴峰值（N·m） | 左脚余载（N） | 新旧峰值差（N·m） |
|---|---:|---:|---:|
"""
    for evt,label in (("E0","800 mm 水平平齐"),("partial","11.16 N·m 限幅余载"),("ground","触地零载"),("air","原离地 5 mm"),("air_refined","联合力矩专项另一个 5 mm 姿态")):
        d0=replay_ref[evt]["diff"]
        txt+=f"| {label} | {d0['archived_peak_Nm']:.3f} | {d0['archived_left_normal_N']:.3f} | {d0['new_minus_old_peak_Nm']:.3e} |\n"
    txt+=f"""
W／A 轮心按新几何重算。基准的归档坐标逐点复现。沿用全精度杆长、下部闭环分支与有向法线，并保持 G1/G2 角参数、安装相位、轮径、分带与 14 mm 偏置 Roll-first、锁定 Yaw。主比较均为 μ=0.45、CoP 内缩 5 mm、5 mm 有效承压网格、100 kPa 上限、15 kg。主动 ±50° 和 θ=90°±10° 为数学窗。

{lk('CAD 八电机坐标','CAD八关节重心坐标.csv')} · {lk('同帧回归差异','A新旧回归差异.csv')} · {lk('回归全证据','A关口成对回归.json')} · {lk('关节电机手册',MOTOR)}

## B. 匹配预算的单变量与组合

| 几何 | 800 mm 峰值（N·m） | 较差侧余载（N） | 触地零载峰值（N·m） | 离地 5 mm 峰值（N·m） |
|---|---:|---:|---:|---:|
"""
    indexed={q["id"]:q for q in checked}
    for id,t in variants.items():
        u=indexed.get(id,{})
        cols=[u.get(evt,{}).get("worse") for evt in ("remaining","ground","air")]
        txt+=f"| {id} | {num(t['neutral'].get('peak_Nm'))} | {' | '.join(num(z) for z in cols)} |\n"
    txt+=f"""
原尺寸、十个单变量及 {len(mods)} 套组合同用归档种子。每侧重新适配几何并独立配载。单足端点右／左腿各自承载 147.15 N，足底锚定、对侧三分力为零、四轮离地。两侧使用相同验收条件。镜像复核交换左右和同一球面组内的主动轴序，最大主动角差 **{mirror:.2e}°**。已搜索的双侧局部最优有不同数值时，将另一侧较好的同工况姿态镜像后重建压力方程，保留两份完整见证及原试案。独立虚功差分最大误差 **{max((z['virtual_work_Nm'] for z in build_metrics_readonly()),default=0.):.2e} N·m**。

{best['id']} 的触地零载代表见证所需最大绝对 Pitch 为 **{f_best['ground_pitch_Nm']:.3f} N·m**，其最小 CoP 留边裕量 **{f_best['cop_margin_mm']:.3f} mm**，压力裕量 **{f_best['pressure_margin_kPa']:.3f} kPa**，最小主动角裕量 **{f_best['ground_range_deg']:.5f}°**。各几何杆件采用等效线密度和段中点，按 CE 整段计算 CPE，增减量抵销自同位置机身预算。OD=145.5 mm 的数据保留，低于历史 150 mm 筛选线，D 回接、轴座及干涉仍需实体匹配。保留的非支配证据均已独立复核。
"""
    if top_single:
        txt+=f"\n单变量中，**{top_single['id']}** 的较差侧余载为 **{top_single['remaining']['worse']:.3f} N**，可作为组合收益的独立对照。"
    for z in mods:
        t=z["config"]
        txt+=f"\n- {t['id']} 采用 **{', '.join(i['name'] for i in z['singles'])}**，对应独立尺寸各保持原 ±3% 档。关联单变量证据及选用准则见组合登记。"
    txt+=f"""

{lk('全尺寸与质量','全几何参数与中立质量清单.csv')} · {lk('组合登记','B组合选择登记.json')} · {lk('双侧载荷与裕量','左右单足同帧载荷与裕量.csv')} · {lk('双侧镜像残差','双侧镜像与机构残差.csv')} · {lk('独立 Pareto 表','同工况双侧独立Pareto与尺寸.csv')} · {lk('对照图','五杆尺寸与较差侧卸载.png')}

## C. 单项质量位移与重选

每个代表几何执行同一批八个单项位移。电池或剩余机身预算沿 x、z 各偏移 ±20 mm。保留原侧向对称 y=0。同姿态阶段对相同接触模型分别重求左右载荷。0.650 kg 电池移动 20 mm 对整机局部质心的直接位移为 0.867 mm；C021 其余机身预算做同移量时为约 5.145 mm。坐标再随各姿态机身旋转变换。

"""
    cs=read("C重选档位登记.json")
    if cs["chosen"]:
        txt+=f"较差侧余载的最大同姿态变化选用 **{cs['chosen']}** 档，代表样本最大绝对变化 **{cs['previous_effect_N']:.3f} N**。下表给出同档在相同判据下再重选的变化。\n\n"
        txt+="| 几何 | 支撑侧 | 位移后重选余载（N） | 相对同姿态变化（N） |\n|---|---|---:|---:|\n"
        for q in nonlinear:
            y=q["outcome"]
            label=q["side"]+("（镜像补证）" if (q.get("outer") or {}).get("source") else "")
            txt+=f"| {q['id']} | {label} | {num(y.get('unload_normal_N'))} | {num(q.get('reselect_given_fixed_delta_N'))} |\n"
    else:txt+="固定位移档未找到可公平重选的同时可行对照。\n"
    txt+=f"""
全表列出压力无解或端点可行状态变化的档位。无解的定姿保留状态和源姿态，其余载栏留空。其他位移档停在同姿态比较。位移方向与效应绑定于当前体态，未作为实际机身方案冻结。

{lk('位移及同姿态／重选差值','C质心位移独立对照.csv')} · {lk('选中位移的登记','C重选档位登记.json')} · {lk('重选镜像补证','C重选镜像补证.json')}

## D. 800／450 mm 兼容性

800 mm 水平 E0 的承压、准静态力矩及几何结论见上表。450 mm 四轮端点保持两侧每只辅轮至少 10 N、两主轮承载和主轮 ±4 N·m 数值驱动／制动力矩约束，分带辅轮切向力按保守零值。对原尺寸及代表候选保留水平足板和有界的理想收纳 Pitch 扫查，足板和轮之间的净距采用简化外包络。负值定位冲突，正值需连同采样保守边界评估。最大净空角度与最大净空且避轮角度分别保存。

| 几何 | 收纳假设 | 四轮静力 | 双脚较小离地净空（mm） | 足板／轮最小代理净距（mm） | 20／39 mm 分级 |
|---|---|---|---:|---:|---:|
"""
    for q in wt:
        if "mode" not in q:
            txt+=f"| {q['geometry']} | 无根 | 未取得 | — | — | 0 |\n"
            continue
        txt+=f"| {q['geometry']} | {q['mode']} | {'通过' if q['eq'] else str(q['wheel_450_status'])} | {num(q['sole_min_mm'])} | {num(q['plate_wheel_min_mm'])} | {q['safe_20_39_grade']} |\n"
    txt+=f"""
四轮静力共有 **{len(wres)}** 条配载记录。两种收纳选角规则对各几何都选中同一角度，按实际姿态去重为 **{len({(q['id'],q['wheel_root'],q['park_intrinsic_pitch_deg']) for q in wres})}** 个见证。局部收纳最高达到 **{wgrade} mm 等级**。同时取得独立四轮复核和 20 mm 级以上代理的几何数为 **{len(valid_wheel)}**。原 C021 的水平足板条件和候选按同一数值边界比较。建议保留本轮较差侧改善方向及原尺寸作为回归，是否采用取决于脚掌、轴座及轮组的真实空间和承载复核。三个代表几何在 2° 采样下，20／39 mm 最小绝对理想 Pitch 角分别为 **+86°／+92°**，按各自最低采样角重新独立配载。收纳角属于理想保持假设，尚无实体限位、该角域扫掠及材料承载见证。450 mm 定姿证据仅适用于这些姿态。

{lk('兼容性与净空','统一兼容判定.csv')} · {lk('收纳代理图','轮式端点脚掌和轮组净空.png')} · {lk('450 mm 逐姿态','D轮式兼容逐案.jsonl')} · {lk('轮式独立重建','D轮式独立复核.jsonl')} · {lk('分级最低采样角','D分级收纳最低采样角与配载.json')}

## 执行账与停点

本专项运行 **{len(bill)}／1,200** 次，第六轮累计 **{OLD+len(bill):,}／24,000** 次。各几何包、质量位移包均按单配置额度独立记账。首轮回归调用接口的参数名曾冲突，修正发生在实际求解分发前。失败状态、迭代止限和压力求解日志完整归档。现提交三方审核。

{lk('验收与追溯','验收与追溯.json')} · {lk('失败姿态','失配与局部搜索终止索引.csv')} · {lk('逐次账','合并调用账.jsonl')} · {lk('复现说明','复现说明.md')} · {lk('结果指纹','结项文件_SHA256.json')}
"""
    (HERE/REPORT).write_text(txt,encoding="utf-8")


def build_metrics_readonly():
    return [dict(virtual_work_Nm=float(r["virtual_work_Nm"]))
                for r in n.read_csv(HERE/"左右单足同帧载荷与裕量.csv")]


if __name__=="__main__":main()

