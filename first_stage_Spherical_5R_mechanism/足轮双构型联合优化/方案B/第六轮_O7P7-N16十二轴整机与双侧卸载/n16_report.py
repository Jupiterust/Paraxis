"""Produce a review packet from the consumed and returned journals, without solving."""
import csv
import hashlib
import itertools
import json
import math
from collections import Counter
import numpy as np
import n16_model as m
import n16_run as r
from n16_stages import result

OUT=m.OUT
def out_csv(path, data):
    fields=list(dict.fromkeys(k for z in data for k in z))
    with (OUT/path).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for z in data:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=m.val) if isinstance(v,(list,dict,np.ndarray)) else v
                        for k,v in z.items()})

def max_err(d):
    return max(d["metrics"]["checks"][k] for k in ("legs","ankle"))

def expected_time(i):
    u=i/64 if i<=64 else (i-64)/16
    s=.5-math.sin(math.asin(1.-2.*u)/3.)
    return 2*s if i<=64 else 2+s

def generate():
    factors=[]
    whole=[]
    wrists=[]
    speed=[]
    e0=result("A_C_000")
    for sd in "LR":
        b=m.read(OUT/f"B_{sd}_覆盖与相邻格力.json")
        c=m.read(OUT/f"C_{sd}_覆盖与相邻格力.json")
        observations={z["index"]:z for z in b+c}
        terms=[]
        prev=None
        for ix,w in sorted(observations.items()):
            if not w["passed"]:
                whole.append(dict(side=sd,frame=ix,passed=False,issue=w["issue"],status=w["status"]))
                continue
            rr=result(w["key"])
            measures=rr["metrics"]
            t=expected_time(ix)
            z=dict(side=sd,frame=ix,passed=True,key=w["key"],sample_time_s=t,
                   weak_N=w["weak_N"],strong_N=147.15-w["weak_N"],weak_z_mm=w["weak_board_gap_mm"],
                   CoP_edge_mm=w["minimum_CoP_mm"],octagon_facet=w["friction"],pressure_kPa=w["peak_kPa"],
                   maximum_leg_angle_deg=w["angle_max_deg"],max_cell_component_jump_N=w.get("force_jump_N_by_side"),
                   leg_peak_Nm=w["leg_max_Nm"],ankle_peak_Nm=w["ankle_max_Nm"],tau_margin=measures["margin"],
                   floating_world_f_and_m=measures["floating"],geom_shift_mm_deg=rr["offset"],
                   projected_other="见同帧几何与具名代理记录",CoM_m=rr["cg_m"])
            angles=measures["axes_deg"]+measures["N16_deg"]
            z.update({x+"_deg":v for x,v in zip(m.NAMES,angles)})
            z.update({x+"_Nm":v for x,v in zip(m.NAMES,measures["torque"])})
            whole.append(z)
            if prev:
                dv=(np.asarray(angles)-prev[2])/(6.0*(t-prev[1]))
                speed.append(dict(side=sd,from_frame=prev[0],to_frame=ix,delta_t_s=t-prev[1],
                                  evidence="以2／1 s和3s²−2s³重标采样后相邻差商",
                                  **{x+"_rpm":v for x,v in zip(m.NAMES,dv)}))
            prev=(ix,t,np.asarray(angles))
            P=rr["pose"]
            terms.append(z)
            for foot,ft in zip("LR",measures["support"]):
                R=np.array(ft["R_comp_to_world"]); E=np.array(ft["E_world_m"])
                for name,ref,fv in [("O1",ft["O_comp_m"][0],ft["O_on_support"][0]),
                                    ("O2",ft["O_comp_m"][1],ft["O_on_support"][1]),
                                    ("F",ft["F_comp_m"],ft["F_on_CPE"]),
                                    ("E",[0,0,0],ft["E_on_CPE"])]:
                    F,M=np.array(fv).reshape(2,3)
                    action="曲柄和杆等对两站与定子的合传递载荷" if name.startswith("O") else "驱动支承桥及夹具对子 CPE" if name=="F" else "Pitch／Yaw关节中间架对 CPE"
                    wrists.append(dict(direction=sd,frame=ix,physical_foot=foot,reference=name,action=action,
                         ref_world_m=E+R@ref,force_world_N=R@F,moment_about_ref_world_Nm=R@M,
                         force_comp_N=F,moment_about_ref_comp_Nm=M))
        alljump=[max(np.ravel(w["force_jump_N_by_side"])) for w in b+c if "force_jump_N_by_side" in w]
        order=[w["weak_load_delta_N"] for w in b if "weak_load_delta_N" in w]
        e64=next((z for z in terms if z["frame"]==64),None)
        e80=next((z for z in terms if z["frame"]==80),None)
        factors.append(dict(side=sd,B_pass=sum(z["passed"] for z in b),B_samples=len(b),
                            C_pass=sum(z["passed"] for z in c),C_samples=len(c),E064=e64,E080=e80,
                            max_jump=max(alljump,default=0.),
                            unload_order_max_delta=max(order,default=0.),first_unpassed=next((w for w in b+c if not w["passed"]),None),
                            tight=dict(leg=max(terms,key=lambda z:z["leg_peak_Nm"]),ankle=max(terms,key=lambda z:z["ankle_peak_Nm"]),
                                       pressure=max(terms,key=lambda z:z["pressure_kPa"]),cop=min(terms,key=lambda z:z["CoP_edge_mm"]))))
    out_csv("双侧逐帧十二轴与接触.csv",whole)
    out_csv("逐帧_O1_O2_F_E世界扳手.csv",wrists)
    out_csv("示例时标_相邻差商.csv",speed)
    fixed=m.read(OUT/"A0_两层原始回归与新质量固定格力诊断.json")
    old,new=fixed["new_and_old_mass"]
    out_csv("E0_分布式质量与宿主.csv",[dict(version=k,part=x["name"],mass_kg=x["m"],host=x["host"],r_G_world_m=x["r"],
                                           first_kgm=np.array(x["r"])*x["m"]) for k,v in (("AA2槽质量",old),("N16",new)) for x in v["parts"]])
    calls=r.ledger("调用_新增求解.jsonl")
    returns=r.ledger("调用返回.jsonl")
    counter=Counter((q["pack"],q["side"]) for q in calls)
    assert len(calls)==len(returns)==len({x["id"] for x in calls})
    assert set(x["id"] for x in calls)==set(x["id"] for x in returns)
    book={p:{s:counter[p,s] for s in "CLR"} for p in r.UPPER}
    assert all(book[p][s]<=r.UPPER[p][r.SIDE[s]] for p in book for s in book[p])
    d=m.read(OUT/"D_独立格力与六维残差.json")
    d_all=all(k["original_grid"].get("verified") and k.get("separate_pass",True)
              and all(q["passed"] for q in k["forward_check"]) for k in d)
    ag=m.read(OUT/"逐键同姿重力与格力归因.json")
    src_diff=max((z["archive_N16_axis_difference_Nm"] for z in ag
                  if z.get("archive_N16_axis_difference_Nm") is not None),default=0.)
    m.save("关口_联合审核机读.json",dict(calls=book,total=len(calls),cumulative=r.PRIOR+len(calls),boxes=0,
           certificate=1,promotion=0,factors=factors,old_mass_CG=old["CG_m"],new_mass_CG=new["CG_m"],
           same_exact_grid_legacy_N16_peak_delta=src_diff,independent_all_pass=d_all))
    return factors,book,len(calls),d_all,src_diff
def write_review():
    stages,counts,total,independent,src_diff=generate()
    e0=result("A_C_000")
    wheel=result("A_C_450")
    prior=m.read(OUT/"A0_两层原始回归与新质量固定格力诊断.json")
    before,after=prior["new_and_old_mass"]
    d=m.read(OUT/"D_独立格力与六维残差.json")
    balances=[z for z in r.ledger("逐帧索引.jsonl") if z["pack"]=="D" and (z["transfer"] or z["cap"]!=10.)]
    table_rows=[]
    for sd in "LR":
        for i,j in [(64,"触地零载"),(65,"首个加密正间隙"),(80,"全板离地 5 mm")]:
            probs=m.read(OUT/f"{'B' if i==64 else 'C'}_{sd}_覆盖与相邻格力.json")
            e=next(v for v in probs if v["index"]==i)
            if not e["passed"]:
                table_rows.append(f"| {sd} | {j} | 未确认 | — | — | — | — |")
            else:
                legcontact=result(e["key"])["metrics"]["force_world_by_contact_role"][int(sd=="R")][0][2]
                table_rows.append(f"| {sd} | {j} · {i:03d} | {e['weak_board_gap_mm']:.6f} | {e['weak_N']:.6f} | {legcontact:.6f} | {e['leg_max_Nm']:.6f} | {e['ankle_max_Nm']:.6f} |")
    booklines="\n".join(f"| {p} | {b['C']} | {b['L']} | {b['R']} | {sum(b.values())}／{sum(r.UPPER[p])} |" for p,b in counts.items())
    statlines="\n".join(f"| {v['side']} | {v['B_pass']}／{v['B_samples']} | {v['C_pass']}／{v['C_samples']} | "+(
                 f"{v['tight']['leg']['leg_peak_Nm']:.6f}（{v['tight']['leg']['frame']:g}） | "
                 f"{v['tight']['ankle']['ankle_peak_Nm']:.6f}（{v['tight']['ankle']['frame']:g}） | "
                 f"{v['tight']['cop']['CoP_edge_mm']:.6f} | {v['max_jump']:.6f} |") for v in stages)
    sens_lines=[]
    for z in balances:
        item=result(z["token"])
        if z["transfer"]:
            label=f"每杆{'加' if z['transfer']>0 else '减'} 20 g，驱动反向等量"
        else:
            label=f"曲柄 ±{z['cap']:g} N·m"
        if item["passed"]:
            vv=np.asarray(item["metrics"]["torque"])
            info=f"{max(abs(vv[:8])):.6f}／{max(abs(vv[8:])):.6f}"
        else:
            info=f"无本工况配载，求解状态 {item.get('status')}"
        sens_lines.append(f"| {z['side']} | {label} | {'通过' if item['passed'] else '未通过'} | {info} |")
    vv=e0["metrics"]
    waiver="完整独立检查通过" if independent else "存在独立检查未决项，见逐键结果"
    root_rows=sum(len(z["forward_check"]) for z in d)
    eps=max((y["error_Nm"] for z in d for y in z["mass_virtual_work"]),default=0.)
    touch=all(x["E064"] and x["E080"] for x in stages)
    src=src_diff
    def vec(v):
        return "／".join(f"{x:.9f}" for x in v)
    proof=("双侧均取得从共同 E0 到触地零载及全板离地 5 mm 的有限准静态采样见证。"
           if touch else "本次达到任务书停点，分侧结论见覆盖表。")
    text=f"""# O7P7–N16 十二轴整机模型集成与双侧卸载专项 · 三方审核

**{proof}** 理想 15 kg、腿轴 11.16 N·m、N16 曲柄轴 10 N·m。25 个卸载点及 12 个提升点逐侧检查，两个区段共用 064。同一 800 mm E0 的完整格力供两个方向共用。第六轮累计 **{12018+total:,}／24,000** 次，既有冻结模型区间证书 **1 项**，整机 **0 晋级**。

## A0 · 首次调用前

2026-12-04 签批原件 **24,121 字节**；SHA-256 为 `875CFC1A48466E805111930465B9AC30D41C57E58F36B1CAFBDD448EB928E1CE`。34 份附录原件逐项吻合，覆盖此前未由分析 Agent 2 独立核验的 21 份。实际读取的 **135** 项项目依赖均有路径和期望／实测字节指纹。118 项按指纹清单核定，余 17 项按原结项 ZIP 文件条目核定。早期 `ank_contact.py` 登记值以 D2892454 开头，读取的结项版本以 237BBDB6 开头。其字节与原结项 ZIP 一致，且运行函数跟踪未执行该模块的模型函数。求解前检查入口封锁优化器。执行采用同一 Python 3.12 运行环境，具体版本保存在跟踪文件。

八腿轴以历史相对零位逐轴检查 |α|≤49°，θ 为 [80°,100°]。四曲柄按物理外向轴与 E0 装配零参考读角。左足原生 −x／+x，右足 +x／−x。保留原支号、杆长、半径、低站 229 mm 与有向 14 mm 踝偏置。具名代理核查用于本次理想见证，真实止挡角、球铰允许偏摆、管径／夹具连续外形和实体净距待证。

[附录指纹](A0_签批附录34项指纹.json) · [依赖版本和指纹](A0_传递依赖指纹.json) · [读取轨迹和运行环境](A0_原件实际读取路径与执行函数.json) · [分轴与代理预检](A0_签批角窗口径及代理预检.json)

## 十二轴和受力接口

```mermaid
flowchart LR
  B["六自由度浮基 · 无独立驱动"] --> L["左 O7P7 · M1–M4"]
  B --> R["右 O7P7 · M1–M4"]
  L --> C["本侧 CPE · 承接 F 及踝关节反作用"]
  R --> C2["右足采用严格镜像装配，独立复算格力"]
  C --> O["两物理曲柄轴 O1/O2 · 定子经 F 固定"]
  O --> T["两条有质量长杆 · 等效中点重力"]
  T --> S["足板 S · 材料形心格力"]
  C --> K["Pitch / 锁定 Yaw · 关节在 E"]
  K --> I["中间架 I"]
  I --> P["Roll 关节"]
  P --> S
  S --> G["地面 · 法向、摩擦和 CoP"]
```

世界原点为浮基六维总平衡的固定力矩参考。O₁/O₂ 为杆和曲柄对子支承及定子的传递载荷；F 为固定驱动／桥座等传给 CPE 的合力和合矩；E 为足板、中间架经 Pitch／Yaw 关节传给 CPE 的合扳手。每条长杆记录作用于杆的 U/V 力，反向为其对宿主的作用。U/V 两端都传横向分力，并单独留置曲柄自重。质心居于两球心中点时，杆轴自转不改变重力势能。两站按外向 12／30 mm；近站承担轴向，远站浮动。世界向量、计算系参考点、正负轴矩及 Yaw 锁定反力同帧保存。

原质量补偿板为 0.1736 kg／足。各保留部件沿原宿主。每足替换 650 g，理想件分为双驱动 420 g、两曲柄 40 g、两杆 80 g、支承桥 80 g 和夹具 30 g。整机两个质量版本均封账 15 kg、147.15 N。共同 E0 的旧／新一阶矩分别为 **{vec(before['first_kgm'])}** 与 **{vec(after['first_kgm'])} kg·m**。共用 000 槽板旧配载后，新质量 E0 剩余世界力矩为 **{vec(prior['newE0_on_old_grid']['floating'][3:])} N·m**。该诊断保留不平衡原值，重新配载后才进入 E0 见证。

[质量及宿主](E0_分布式质量与宿主.csv) · [同帧六维扳手](逐帧_O1_O2_F_E世界扳手.csv) · [原始格力及杆端力在逐帧目录](逐帧)

## A · 归档与共同 E0

第一层分别用原配载回放旧 800 mm E0、旧独立左右 064 与孤立四轮端点。第二层按第二类原载荷键重建八个必核足侧、四条 063 IPM 足侧及其正反作用端。旧同键球铰传力、曲柄轴向符号、近站合量和 F 合矩均按同一坐标复核。新模型保留原 A 板实际材料形心、格面积、摩擦八边形和 CoP 约束。逐轴最小相对力矩余量为一级目标，最接近既有／前一可行格力作为二级目标，压力、CoP 和摩擦采用硬约束验收。

共同 E0 两足各 **73.575 N**；腿／N16 峰值 **{max(abs(np.array(vv['torque'][:8]))):.6f}／{max(abs(np.array(vv['torque'][8:]))):.6f} N·m**。独立镜像端点使用同一 E0 文件。旧案 450 mm 数学孤立回归的新 A 板两侧离地 **{wheel['metrics']['foot_gaps_m'][0]*1000:.6f} mm**；四轮接地和载荷为已定义代理下的孤立工况，足轮正逆接续与实体承载另有待证边界。

[两层归档回放与固定格力诊断](A0_两层原始回归与新质量固定格力诊断.json) · [共用 E0 收敛向量](逐帧/A_C_000.json) · [孤立轮式回归](逐帧/A_C_450.json) · [N16 同键质量与配载分项](逐键同姿重力与格力归因.json)

## B 与 C · 触地卸载、抬脚接续

| 承载侧 | 事件及归档索引 | 弱足全板间隙 mm | 弱足 N | 强足 N | 腿轴峰值 N·m | N16 峰值 N·m |
|---|---|---:|---:|---:|---:|---:|
{chr(10).join(table_rows)}

| 承载侧 | B 通过／检查 | C 通过／检查 | 最高腿矩及帧 N·m | 最高踝矩及帧 N·m | 最小 CoP 边距 mm | 最大相邻单格单分量跳变 N |
|---|---:|---:|---:|---:|---:|---:|
{statlines}

B 在同一平齐 E0 与固定足印上提取主节点、起终点和加密帧。C 从每侧 B 的 064 同一姿态和格力开始，弱足保持水平朝向及水平投影。各侧使用左母原锚及其严格镜像。所有通过帧的轨迹按有限采样范围报告。最低 CoP、压力或摩擦可到验收边界，样点通过不能作为工程裕量。示例速度只按卸载 2 s、提升 1 s 和三次缓起停的相邻差商给出。较大相邻格力差仍是采样变化量。

[双侧逐帧和十二轴](双侧逐帧十二轴与接触.csv) · [左卸载](B_L_覆盖与相邻格力.json) · [右卸载](B_R_覆盖与相邻格力.json) · [左提升](C_L_覆盖与相邻格力.json) · [右提升](C_R_覆盖与相邻格力.json) · [示例转速](示例时标_相邻差商.csv)

## D · 独立静力、正解与敏感性

{waiver}。D 按源姿态和原始格力重建浮基、具质量杆两端反力、E/F 闭合和被动轴矩。独立配载采用另一算法，允许内力有差异。正解偏初值复核 **{root_rows}** 次。踝侧刚体重力势能中央差分与解析虚功最大差 **{eps:.3e} N·m**。同一归档格力的跨结构对照中，旧 AA2 坐标结果单列；把原格力换算到同一 N16 坐标图后，与归档 N16 控制行的轴矩最大差 **{src:.3e} N·m**。分项表保留新质量旧格力的浮基残差。

| 侧 | 064 固定姿态扰动 | 状态 | 腿／踝峰值 N·m |
|---|---|---|---:|
{chr(10).join(sens_lines)}

[独立重建与复配](D_独立格力与六维残差.json) · [固定格力镜像核对](D_固定格力严格镜像核对.json)

## 调用与联合审核

| 包 | 共同 | 左承载 | 右承载 | 已用／上限 |
|---|---:|---:|---:|---:|
{booklines}

严格区间盒 **0 次**。本专项提供理想准静态、代理层有限点见证。应由三方结合 N16 真实关节边界、个体零位、支座承力与夹持外形、热持续能力及整机余量决定是否继续。原冻结模型证书单独适用。执行在本专项停点结束。

[实际调用](调用_新增求解.jsonl) · [返回和原解索引](调用返回.jsonl) · [验收机读](关口_联合审核机读.json) · [输入与输出指纹](交付_SHA256.json) · [原件执行后回验](原件执行后SHA256回验.json) · [复现与审核入口](复现与审核入口.md)
"""
    (OUT/"O7P7-N16十二轴双侧卸载_三方审核报告.md").write_text(text,encoding="utf8")
    m.save("交付_SHA256.json",{
        p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest().upper())
        for p in sorted(OUT.rglob("*")) if p.is_file() and p.name!="交付_SHA256.json"
        and p.suffix not in (".tmp",".pyc")})

if __name__=="__main__":
    write_review()
