"""Read-only publication of signed phase III results and ledger."""
from phase3_edge import *

def as_csv(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as file:
        writer=csv.DictWriter(file,fieldnames=keys)
        writer.writeheader()
        for r in rows:
            writer.writerow({k:json.dumps(v,ensure_ascii=False,default=m.val) if isinstance(v,(np.ndarray,list,dict)) else v for k,v in r.items()})

def gather():
    pre=j(OUT/"A0_输入指纹与前置调用账.json")
    refs={Path(r["path"]):r for r in pre["prior_inventory"]}
    imported=set(TRACE)
    assert all(v["actual"]==sha(k) for k,v in refs.items())
    TRACE.clear();TRACE.update(imported)
    st=context();tr=make_track(st)
    for name in ("A_C_000","A_C_450","B_L_063.50_加密","B_R_063.50_加密"):
        source1(name)
    for s in "LR":
        for k in ("63p5","64","65","80"):
            phase2_key(s,k)
    _=m.rows(NATIVE);j(ADR)
    actual=check_actual(refs)
    save("原件回验与实际依赖补充.json",dict(pre_count=len(pre["actual"]),current_active=len(actual),
            stage2_prefix_keys=["C_L_接续_63p5","C_R_接续_63p5","C_L/R_接续_64","C_L/R_接续_65","C_L/R_接续_80"],
            verified_originals=len(refs),all_unchanged=True,current_actual=actual,
            implementation={p.name:sha(p) for p in OUT.glob("phase3*.py")}))
    a=j(OUT/"A_450端点原键重建.json")
    hand=j(OUT/"A_063点5跨版本全格力及凸组合.json")
    geo=j(OUT/"A_450横桥空间证据.json")
    d=j(OUT/"BCD_两向接触及容量门槛.json")
    extra=j(OUT/"D_两向补充证据.json")
    wnd=j(OUT/"D_停止边界与额外探针.json")
    calls=readl(OUT/"求解调用.jsonl")
    ret=readl(OUT/"求解返回.jsonl")
    assert len(calls)==len(ret) and set(z["id"] for z in ret)==set(range(1,len(calls)+1))
    counts=Counter((r["pack"],r["sub"]) for r in calls)
    assert all(counts[p,k]<=v for p,L in BUDGET.items() for k,v in L.items())
    assert all(r["result"] is None or (OUT/r["result"]).is_file() for r in ret)

    field=[]
    support=[]
    for fp in sorted((OUT/"同帧").glob("*.json")):
        rr=j(fp)
        r=rr.get("witness",rr if "metrics" in rr else None)
        if r is None:continue
        t=r["metrics"]["torque"]
        for wr in r["all_wheels"]:
            support.append(dict(record=fp.stem,body_m_rad=r["body"],wheel=wr["wheel"],physical=wr["side"],
                    signed_gap_m=wr["contact_gap_m"],position_m=wr["center"],axis=wr["axis"],force_N=wr["resultant_N"],
                    axle_Nm=wr["axis_torque_Nm"],host_reaction_Nm=wr["host_torque_Nm"],mu_req=wr["mu_required"],phase_unknown=True,
                    same_frame_joint_torque=t,leg_angle_deg=r["angle_deg"],ankle_angle_deg=r["curve_deg"],
                    support_type=r["load_mode"],complete=f"同帧/{fp.name}"))
        for s0,ss in zip("LR",r["corrected_interfaces"]):
            R=np.asarray(ss["R_comp_to_world"])
            E=np.asarray(ss["E_world_m"])
            for interface,ps,fw,action in (
                ("O1",ss["O_comp_m"][0],ss["O_on_support"][0],"曲柄/长杆对支承及定子"),
                ("O2",ss["O_comp_m"][1],ss["O_on_support"][1],"曲柄/长杆对支承及定子"),
                ("F",ss["F_comp_m"],ss["F_on_CPE"],"固定座对 CPE"),
                ("E",[0,0,0],ss["E_on_CPE"],"中间架对 CPE")):
                f,n=np.asarray(fw).reshape(2,3)
                field.append(dict(record=fp.stem,physical=s0,interface=interface,action=action,reference_m=E+R@ps,
                     force_world_N=R@f,moment_world_Nm=R@n,angles_deg=r["angle_deg"]+r["curve_deg"],
                     torque_Nm=t,carrier_yaw_reaction_Nm=ss["yaw_on_CPE_Nm"]))
    as_csv("同帧轮力与十二轴.csv",support)
    as_csv("同帧O1O2FE接口扳手.csv",field)
    as_csv("逆向四轮片段轮相位与滑移.csv",extra["rolling"]+wnd["C1_rolling"]["arc"])
    mixed=[]
    for route,rr in d["routes"].items():
        for n in rr:
            for w in n.get("wheels",[]):
                mixed.append(dict(route=route,s=n["s"],wheel=w["wheel"],physical=w["side"],gap_mm=w["contact_gap_m"]*1000,
                                    role="几何节点",foot_LR_mm=np.array(n["sole_gap_m"])*1000,issues=n["issues"],
                                    static=n.get("static"),conditional="轮轴驻车、承载装配和真实制动未定"))
    for r in d["B1_necessary"].values():
        for w in r["wheels"]:
            mixed.append(dict(route="B1",s=r["s"],wheel=w["wheel"],physical=w["side"],gap_mm=w["contact_gap_m"]*1000,
                              role="零轮载容量括界或轮首触几何",wheel_f_N=[0,0,0],
                              control=r["zero_wheel_necessary"]["axis"],
                              control_torque_Nm=maxabs(r["zero_wheel_necessary"]["tau"]),
                              foot_LR_mm=np.array(r["sole_gap_m"])*1000))
    as_csv("正逆逐轮事件与覆盖.csv",mixed)

    order=d["B1_order"]
    cap_l,cap_h=order["capacity"]["final"]
    near_l,near_h=order["geometry"]["final"]
    q=d["B1_necessary"]["容量两侧后"]
    q0=d["B1_necessary"]["容量两侧前"]
    single=q["zero_wheel_necessary"]
    first=d["B1_necessary"]["轮触地位"]
    stopneg=min(w["contact_gap_m"] for w in q["wheels"])*1000.
    wheels_at=[w["wheel"] for w in first["wheels"] if abs(w["contact_gap_m"])<=EPS_G]
    cedge=wnd["C1_rolling"]
    fmax=wmax=0.
    for aa in cedge["arc"]:
        fmax=max(fmax,maxabs(aa["material_point_slip_components_m"]))
        wmax=max(wmax,abs(aa["signed_arc_m"]))
    lastcorrect=[]
    for zz in wnd["B1_capacity_aware"]:
        if zz.get("replay",{}).get("pass_"):lastcorrect.append(zz["s"])
    corrected_largest=max(lastcorrect,default=None)
    rows_b2=d["routes"]["B2"]
    end_b2=next(z for z in rows_b2 if z["s"]==1.)
    min_b2=min(w["contact_gap_m"] for w in end_b2["wheels"])*1000.
    grouped={p:{k:counts[p,k] for k in L} for p,L in BUDGET.items()}
    all_sum=len(calls)
    stat_table="\n".join(f"| {t} | "+ " / ".join(f"{k} {counts[t,k]}／{limit}" for k,limit in opts.items())+" |" for t,opts in BUDGET.items())
    req=list(wnd["C2_two_feet_hull"])
    cg_gap=1000.*req[0]["hull_x_gap_m"] if req else None
    pheight=min(a["lift_mm"])
    outcome=dict(task=SHA,prior=12317,total=all_sum,cumulative=12317+all_sum,strict_boxes=0,certificates=1,promotion=0,
         calls=grouped,successful_full_forward=False,successful_full_reverse=False,
         B1_nominal_capacity_interval=[cap_l,cap_h],B1_nominal_first_geometric_contact_interval=[near_l,near_h],
         B1_nominal_first_geometric_wheels=wheels_at,B1_last_original_zero_wheel_s=cap_l,
         B1_isolated_corrected_max_s=corrected_largest,B2_h450_min_wheel_gap_mm=min_b2,
         C1_last_fourwheel_s=cedge["last"],C1_only_conditional=True,C1_last_arc_max_mm=wmax*1000,
         C2_dual_foot_CoM_hull_gap_mm=cg_gap,
         stageIII_next_gate="三方审核，不给未获证实的完整双向切换",
         probe_count=dict(B=len(d["probes"]["B"])+1+len(wnd["B1_capacity_aware"]),
             C=len(d["probes"]["C"])+d_probe_count(extra)+len(cedge["probes"])))
    save("阶段III联合审核机读.json",outcome)
    b1text=f"另有带容量的局部修正孤立零轮载见证，最远 s={corrected_largest:g}；相邻连接仍缺。" if corrected_largest is not None else "另试带十二轴容量与 CoP 的一次性局部校正，未新增可放行的零轮载姿态。"
    report=f"""# Paraxis O7P7–N16 阶段 III · 800／450 mm 双向足轮切换三方审核

**已复现两端、063.5 双侧定姿交接及部分足式、轮式片段。正逆向均未取得足与轮之间的载荷交接。** 正向 B1 的基准线先失去零轮载承载能力；逆向 C1 取得一小段以现有轮轴概念作条件的四轮滚动及数值静力见证，仍无首足接载。

## A · 三项前置判定

签批原稿 20,801 字节，SHA-256 为 `{SHA}`。14 处直接引用均可访问。运行前逐项核对实际读取路径和归档清单，执行后复核 **{len(refs)} 项**原件。阶段 I 和 II 分别 195 与 104 条调用，启动及返回 ID 齐备，前置总账 12,317。数学输入、历史归档及实体原件均只读。

- **450 mm 横桥／CPE.0。** 左右控制点的轴线距均约 **2.000 mm**，横桥代理半径 2.000 mm，离散保守扣量 0.343750 mm，余量下界 **−0.343750 mm**，轴线入体均为 false。裁定为**包络未分离**。横桥根部的原生承力外形及可接触面缺证。
- **四轮物理卡。** 两主轮由 E0 原生有向轮轴和 CPE 变换复算；左右辅轮各独立核对 A 点、分带转子、横销概念和宿主坐标。档内左右主轮半径约 83.507188 mm、辅轮 64.165652 mm。两带共轴共速。主轮旧容量只作参考，辅轮按固定轴无转向、理想自由轴核算。真实轮轴承力、拖滞、摩擦、制动及额定输出待证。各轮的自由、驱动和锁止关系列于物理卡和运行说明。
- **063.5 跨版本定姿交接。** 两侧最大单格单分量差均 **2.000 N**。同姿、同分载、同质量和格序。强／弱足约 **146.147324／1.002676 N**，两端 24 空格逐格为零。浮基、分体、力矩盒、摩擦分面和法向加权 CoP 不等式可从两端沿凸组合传播。双侧分别通过定姿解析交接。前后运动仍是有限样点。

[原件与总账前置核对](A0_输入指纹与前置调用账.json) · [执行后指纹](原件回验与实际依赖补充.json) · [横桥局部轴线与实体证据](A_450横桥空间证据.json) · [四轮物理卡](A_四轮物理卡.json) · [063.5 双侧原始格力与算子回放](A_063点5跨版本全格力及凸组合.json)

## 端点 · 同一几何身份及独立静力

共同 E0 为同一完整格力，两足各 **73.575 N**。固定足印的 x 为 0。轮式端点由 handoff 从原键 A_C_450 重建，机身原点高 450 mm，轮式两脚 x 均为 **372.906773 mm**。正载脚保持当时足印，空中才能换落点。轮式两主轮各 **47.954099 N**，两辅轮各 **25.620901 N**。独立逐点配载得到同样法向合力并使四轮切向力为零，绕轴所需矩处于数值零范围。较绝对 20 mm 阈值有 **{pheight-20:.6f} mm** 净余量，距 39 mm 档缺 **{39-pheight:.6f} mm**，两辅轮独立满足 ≥10 N。450 只证端点几何及理想静力。

[450 原键重建、轮力与臂长](A_450端点原键重建.json) · [独立垂向四轮见证](同帧/A_450四轮垂直反力独立.json)

## B · 正向

| 路线 | 最远已查见证 | 第一缺口 |
|---|---|---|
| B1 单足入口 | 原 E0 有限前缀 → 063.5 定姿交接 → 064／065 → 080；零偏差跨构型段在 s={cap_l:.8f} 仍有零轮载配载 | s=[{cap_l:.8f}, {cap_h:.8f}] 出现 L_M2 容量丢失，早于所查轮首触 |
| B2 双足入口 | 共同 E0 到机身下降的五个双足定姿样点，四个降高点有全格力 | s=1 仍为原足印双足站定。最近主轮离地 {min_b2:.3f} mm，未取得零载首触 |

B1 容量括界的后点，L_M2 要求 **{single['tau'][1]:.6f} N·m**，超过 11.16 N·m，最近轮隙仍有 **{stopneg:.3f} mm**。八条腿轴在该点最大绝对角 **{maxabs(q['angles']):.6f}°**，因此该样点先受容量而非 49° 角窗限制。单足在四轮力全零的前提下必须传递由重力唯一确定的合扳手。该截面用独立映射复核。s=[{near_l:.8f}, {near_h:.8f}] 仅为最早已查几何首触括界，{', '.join(wheels_at)} 在同一误差带内为并列。几何首触位的零轮载轴矩和 CoP 均失配。未开放轮反力补偿。{b1text} 有容量校正的 s=0.125 截面仍有 L_N16_1 约 0.301 N·m 超额，最近轮相隔约 127.783 mm。该结果限于所查参考线和有限校正。

[零轮载容量和几何首触括界](BCD_两向接触及容量门槛.json) · [超限前最后同帧格力](同帧/B1_控制轴超限前最后格力.json) · [B2 450 mm 机身双足定姿](同帧/B2_1_双足无轮载.json)

## C · 逆向

C1 零偏差轨迹在 s=0.25 时双足分别仍离地 **{1000*d['C1_contact_disconnection']['foot_gap'][0]:.3f}／{1000*d['C1_contact_disconnection']['foot_gap'][1]:.3f} mm**，最近轮隙 **{1000*d['C1_contact_disconnection']['known_min_wheel_gap_m']:.3f} mm**，故当时无接触可平衡重力，开放 C2。独立以原轮式分支、水平轴和同一 CPE 姿态核验一段平面四轮运动，得到条件性滚动和静力见证至 **s={cedge['last']:.8f}**。相同平面修正族在 s=0.01953125 的悬足最大偏差约 23.588 mm，越过 20 mm 原锚限；尚未接通足底承载。四轮弧长绝对值至该末点约 **{wmax*1000:.3f} mm**，所列材料点闭合残差不大于 **{fmax:.3e} m**，采用各轮独立相位和分带辅轮共轴共速假设。实物轮轴、摩擦及 450 横桥未决仍约束这段证据。

C2 在受检候选中缺少轮与足共载。同姿态双足几何共触的一个候选 s=0.125，四轮均正间隙，质心投影超出双足凸包约 **{cg_gap:.3f} mm**，该姿态无法纯足式承载。其余三个左足先触候选轮力同样为零，CoP 及十二轴联合容量不足。逆向脚首次接载与末轮卸载均未发生在可行见证中。

[逆向轮式片段与独立见证](D_停止边界与额外探针.json) · [共触和轮角记录](D_两向补充证据.json) · [逆向轮相位与无滑位移](逆向四轮片段轮相位与滑移.csv) · [C2 左足唯一承载的合扳手反证](D_C2孤立左足_合扳手反证.json)

## 双向验收停点

```mermaid
flowchart LR
    E["800 mm 共同 E0"] --> S["063.5 定姿格力交接"]
    S --> T["064／065／080 有限见证"]
    T --> L["B1 首轮前容量瓶颈"]
    E --> F["B2 双足下降"]
    F --> N["主轮仍离地"]
    Z["450 mm 四轮端点"] --> W["C1 小段条件性纯滚动"]
    W --> M["首足接载缺口"]
    Z --> K["C2 共触或左足接触样点"]
    K --> J["接触凸包和容量缺口"]
```

首轮零载后正载、辅轮上升／下降穿越 5 N 以及末承载足或末轮的解除均无通过记录。原 450 mm 端点四轮正载不是接续中的首载事件。每个已算工况保留物理轮、足侧、三向格力、十二轴及 O₁／O₂／F／E 六维扳手。轮轴矩与对宿主反作用分别登记。最小缺证为同一足印上能够在十二轴容量内完成的首轮零载入点，以及逆向可把四轮支撑延续到首足接地并取得正载的同帧几何与载荷。实体取证侧仍需横桥最终外形、安装允许接触区及辅轮真实转轴／支承和滚动或制动资料。

[正逆事件与覆盖表](正逆逐轮事件与覆盖.csv) · [同帧轮力和十二轴](同帧轮力与十二轴.csv) · [接口力矩与作用点](同帧O1O2FE接口扳手.csv)

## 调用与复现

| 包 | 实际次数／上限 |
|---|---:|
{stat_table}

新增求解 **{all_sum} 次**，累计 **{12317+all_sum:,}／24,000 次**。严格区间盒 0 次，既有证书 1 项，整机 0 晋级。D 保留单足双单纯形 500 次内迭代停止记录，以同帧原格力独立回读和零切向配载取得见证。四轮平面诊断将归档 `tested_deg=null` 初次误读为踝角零位，已复用原端点空值口径恢复水平足板，留存初次诊断。三方联合审核停点。

[调用](求解调用.jsonl) · [返回](求解返回.jsonl) · [机读验收](阶段III联合审核机读.json) · [复现说明](复现说明.md) · [交付指纹](交付_SHA256.json)
"""
    (OUT/"Paraxis_O7P7-N16阶段III三方审核报告.md").write_text(report,encoding="utf8")
    save("交付_SHA256.json",{p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob("*"))
         if p.is_file() and p.name!="交付_SHA256.json" and p.suffix not in (".pyc",".writing")})
    print(outcome)

def d_probe_count(p):
    return int(p["extra_probes_count"]["C"])
if __name__=="__main__":
    gather()
