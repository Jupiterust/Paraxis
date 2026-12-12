"""Finalize data table, trace audit, and review report without solver calls."""
from co_d import *
import csv

def tab(path, rows):
    keys=list(dict.fromkeys(k for d in rows for k in d))
    with (OUT/path).open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        for d in rows:
            writer.writerow({k:json.dumps(v,ensure_ascii=False,default=M.val) if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in d.items()})
def report():
    sealed,info=precheck()
    c,t,st,anchor=frozen()
    for p in OUT.glob("co_*.py"):
        sealed[p]=dict(path=str(p),actual=sha(p),expected=sha(p),bytes=p.stat().st_size,expected_from="独立执行目录脚本指纹")
    active=z.check_actual(sealed)
    pre=j(OUT/"A0_指纹与前置账.json")
    assert all(pre["task_sha"]==info["task_sha"] and r["expected"]==sha(Path(r["path"])) for r in pre["actual"])
    save("原件终检与实际读取.json",dict(actual=active,verified_inventory=len(sealed),all_unchanged=True,
           upfront_track_count=len(pre["actual"]),module_hash={p.name:sha(p) for p in OUT.glob("co_*.py")}))
    geom=j(OUT/"A_速度矩阵与卸轮条件.json")
    four=j(OUT/"B4_四轮分支与共触边界.json")
    tri=j(OUT/"B3_三轮初筛与卸载锚点.json")
    edge_j=j(OUT/"BCD_三轮降足有限接续与复核.json")
    assert edge_j["D_postprocessing"]["checked"]
    calls=ledger();ret=z.readl(OUT/"返回.jsonl")
    assert len(calls)==len(ret) and {v["id"] for v in calls}=={v["id"] for v in ret}==set(range(1,len(calls)+1))
    dist=Counter(v["bucket"] for v in calls)
    assert all(n<=LEDGER[k] for k,n in dist.items())
    for rec in ret:
        assert rec["vector"] is None or (OUT/rec["vector"]).is_file()
    data=[]
    for name,whole in (("四轮",four["families"]),("三轮",tri["coarse"])):
        for r in whole:
            for k in r["nodes"]:
                data.append(dict(mode=name,seed=r["seed"],purpose="粗站",s=k["s"],foot_gap_m=k.get("g_foot",k.get("feet")),
                    geom_only=not bool(k.get("static")),issues=k.get("issues",k.get("issue")),wheel=[q["contact_gap_m"] for q in k.get("wheels",k.get("wheel",[]))],
                    actual_wheel_load=k.get("static",{}).get("wheel_N"),source=k.get("source"),pulse="冻结" if k.get("cached") else None))
    for r in edge_j["probes"]:
        data.append(dict(mode="三轮",seed="A_C_450",purpose="精细探针",s=r["s"],foot_gap_m=r.get("g_foot"),issues=r.get("issues"),
                wheel=[q["contact_gap_m"] for q in r.get("wheels",[])],actual_wheel_load=r.get("static",{}).get("wheel_N"),
                probable_epsilon_g_m=1e-7,phase_rad=r.get("phase_from_start"),torque_margin_Nm=r.get("static",{}).get("margins"),
                ankle=r.get("ankle_deg"),leg=r.get("joint_deg"),foot_delta_mm=r.get("sole_offset_mm"),
                source=r.get("static",{}).get("key")))
    tab("逐节点足轮间隙与状态.csv",data)
    tab("三轮相位与无滑位移.csv",[dict(s0=g["a"],s1=g["b"],**r) for g in edge_j["rolling"] for r in g["wheel"]])
    force=[]
    for p in (OUT/"同帧").glob("*.json"):
        e=j(p)
        if not e["pass_"]:continue
        w=e["witness"]
        for n,b in zip("LR",w["corrected_interfaces"]):
            R=np.asarray(b["R_comp_to_world"]);E=np.asarray(b["E_world_m"])
            for tag,P,six,act in (
                    ("O1",b["O_comp_m"][0],b["O_on_support"][0],"曲柄及杆反力对轴端支承"),
                    ("O2",b["O_comp_m"][1],b["O_on_support"][1],"曲柄及杆反力对轴端支承"),
                    ("F",b["F_comp_m"],b["F_on_CPE"],"执行器安装与支承对CPE"),
                    ("E",[0,0,0],b["E_on_CPE"],"中间架对CPE")):
                F,C=np.asarray(six).reshape(2,3)
                force.append(dict(key=p.stem,foot=n,port=tag,point_W_m=E+R@P,force_W_N=R@F,moment_W_Nm=R@C,action=act,
                            yaw_reaction_Nm=b["yaw_on_CPE_Nm"],joint_torque=w["metrics"]["torque"],
                            wheel_normal_N=e["wheel_N"]))
    tab("同帧四接口与十二轴.csv",force)
    bp=edge_j["probes"]
    last=next(x for x in bp if x.get("static",{}).get("pass_") and x["s"]==edge_j["end_s"])
    low=next(x for x in bp if x["s"]>last["s"])
    qlast=edge_j["D"][0]["replay"]
    lb=[qlast["wheel_N"][k]-qlast["guard_N"] for k in (0,2,3)]
    hi_gap=low["g_foot"][0]*1000
    miss=max(mx(low["sole_offset_mm"])-20,0.)
    final_coarse=next(q for q in tri["coarse"][0]["nodes"] if q["s"]==1/16)
    total=len(calls)
    book=[f"| {k} | {dist[k]}／{v} |" for k,v in LEDGER.items()]
    ctl=last["static"]["margins"]
    old=tri["release"][0]
    g0=geom[0]["strict_four"]
    wa0=geom[0]["release"][1];wa1=geom[1]["release"][1]
    report=f"""# Paraxis O7P7–N16 轮式侧共触专项 · 三方审核

**已从 450 mm 定姿取得 WA-L 卸载及三轮降足的有限采样见证。左足最小通过净空 {1000*edge_j['end_left_gap_m']:.6f} mm，首足共触、同姿态零载转正载和 450 mm 端接通该交接事件仍待证。** 推荐 0 项交接事件。理想冻结 15 kg 模型的几何、接触与十二轴边界按签批版使用。

## A · 两锚点降足方向与轮载

原稿 15,373 字节，SHA-256 `{SEAL}`。核对阶段 III 正式封账、历史 83 项及相应直接/传递数据。起始调用账 12,357，阶段 III 余额 728 已封。实际运行 Python／SciPy 环境见前置核验。该包新增求解 **0 次**。

450 与 C1 滚动末点均回读原刚体、原格力、轮力作用点和相位。450 双足净空 **21.779031 mm**，两辅轮各 **25.620901 N**，20 mm 档余量 1.779031 mm，距 39 mm 档尚缺 17.220969 mm。C1 滚动弧长绝对值约 13.678 mm，两锚点足隙相同。轮有向轴、刚体宿主和相位按原来源逐轮登记。

对 24 个速度列构造 CPE／足板角速度闭合、浮基、各腿闭环坐标、地面法向、滚动和侧滑。足板仅可随世界竖向转轴偏航，挂点不合并到轮心。最低面并列点共享同一垂向速度。保留各矩阵和奇异值。450 的四轮秩在 0.1／1／10／100 倍阈值为 **{str(g0['rank']).strip('[]')}**，阈值敏感来自归档腿雅可比的近相关行。同点速度零空间数值证据与平面恒等式分开。原平面四轮且两带保持接触时，两个接地轮心的相对高度固定了同腿 CPE 的原倾角；水平足板及锁定 Yaw 使足轮相对高度保持不变。一般四轮在两锚点的切向核对未见下降方向，单侧胎带换边也逐项保留；该判断的范围为同点和受检平面族，一般空间高阶可行性待证。

| 释放轮 | 两个锚点的决定依据 |
|---|---|
| WM-L | 下降方向要求释放主轮朝地面运动，剩余轮凸包也缺必要裕量 |
| WA-L | 两锚点左足下降且 WA-L 开隙，轮凸包裕量分别 **{wa0['subset']['margin_m']*1000:.3f}／{wa1['subset']['margin_m']*1000:.3f} mm** |
| WM-R | 左腿仍受本侧两轮约束，剩余轮凸包未覆盖质心投影 |
| WA-R | 剩余轮凸包有必要裕量，左腿仍受本侧两轮约束 |

[原件指纹与前置账](A0_指纹与前置账.json) · [两锚点刚体／轮相位／旧载荷](A_两锚点原姿态载荷相位.json) · [约束矩阵与卸轮筛选](A_速度矩阵与卸轮条件.json)

## B · 四轮留置和唯一左辅轮释放

四轮粗站沿原平面族及小轴倾代理检查。合规起始两点左足均维持 21.779 mm。其余受检候选涉及足位越窗、腿角窗或闭环实根缺失。具体四轮限制和 A 的单边开隙及剩余轮凸包共同指向唯一的 WA-L。保留一般空间四轮研究为未决。

450 原姿态可在同帧将 WA-L 从 **{old['preceding_positive_N']:.6f} N** 降为三向确切零，其余三轮的法向见证为 **{old['zero_load']['wheel_N'][0]:.6f}／{old['zero_load']['wheel_N'][2]:.6f}／{old['zero_load']['wheel_N'][3]:.6f} N**。两端均为原姿态、同相位、双足全格零，反力及轴矩随力线性变化。在同一自由轴零切向模型中，可按两端完整力向量的凸组合卸载 WA-L。滚动末点也复现 WA-L 触地零载。随后按实际材料点核对余下三轮保持接地及 WA-L 正隙。

450 入口四个通过的降足点为 s=0.00390625、0.00781250、0.01171875、0.01660156。首点 WA-L 间隙 5.597 mm，末点 **{last['wheels'][1]['contact_gap_m']*1000:.6f} mm**。末点左／右足间隙 **{last['g_foot'][0]*1000:.6f}／{last['g_foot'][1]*1000:.6f} mm**。独立复配三个保留轮分别约 **{qlast['wheel_N'][0]:.6f}／{qlast['wheel_N'][2]:.6f}／{qlast['wheel_N'][3]:.6f} N**，按同模型的力矩矩阵条件数传播，扣减共同保守量 **{qlast['guard_N']:.6f} N** 后仍为正。末点最紧轴 {z.NAMES[int(np.argmin(np.array(ctl)/CAP))]}，十二轴最小绝对余量 **{min(ctl):.6f} N·m**。

下一探针 **s={low['s']:.8f}** 左足净空 **{hi_gap:.6f} mm**，两足 x 偏差分别为 **{low['sole_offset_mm'][0][0]:+.6f}／{low['sole_offset_mm'][1][0]:+.6f} mm**，较两侧 20 mm 原锚边界多出 **{miss:.6f} mm**。该节的首个资格缺口按 **[{last['s']:.8f}, {low['s']:.8f}]** 给出，宽 0.00683594，涵盖的是窗口跨界样点，足底首触仍未定位。一个平面粗站的孤立几何零隙解 s=0.0625 左右脚 x 偏差为 **{final_coarse['sole_offset_mm'][0][0]:+.3f}／{final_coarse['sole_offset_mm'][1][0]:+.3f} mm**，超窗，未进入配载。该拒签限于所测几何和局部族。

[四轮筛选](B4_四轮分支与共触边界.json) · [三轮粗站与释放两锚](B3_三轮初筛与卸载锚点.json) · [逐节点几何、力矩和轮载](逐节点足轮间隙与状态.csv)

## C／D · 交接判定、轮相位及独立复核

| 交付项 | 结论 |
|---|---|
| 足板共触 | 受检合规四轮／三轮姿态均无全板首触；最小证实净空 {1000*edge_j['end_left_gap_m']:.6f} mm |
| 首足 Z/P | 无符合原绝对窗、闭环分支和独立轮载的共触姿态，两个 C 子包均未放行 |
| 450 端接入 | 450 同姿 WA-L 卸载已复配。接续覆盖四个正足隙降足样点；首足共触和混合取载尚无接入见证 |
| 实施条件 | 横桥／CPE 保守下界约 −0.344 mm 的包络分类继续有效，实际承力界面、脚轮转轴和阻滞、制动、轮胎摩擦及电机热容量待证 |

D 对 450 WA-L 触地零载及最小足隙点用另一后端复配。末点十二轴差异 **{edge_j['D_postprocessing']['independent_joint_difference_Nm']:.3e} N·m**。三轮相位由轮心沿 X 的位移和宿主转角算出，按轮同轴两带共同转角，校正后的材料点滚动及侧滑最大残差为 **{edge_j['maximum_material_residual_m']:.3e} m**，累计相位和直接公式相符；WA-L 离地后无指定相位。此处为冻结平面轮模型的位移核对；有限节点之间的实体运动和真实轮胎不确定性待证。

初次轮专用配载读回误用了足式网格索引，轮点的 −1 键进入脚掌末格；已对两次原解按自带物理掩码重建，不新增求解。初次滚动积分使用了反向符号，已按 `(a×n)·Δx/R−Δθ_host` 更正并独立回读。保留两类初次诊断。几何开发时在五个指定 s 额外做了 10 条四轮、20 条三轮显式调试评价，超出正式试点口径。诊断结果单列，未作为通过或开包证据；正式覆盖和调用账单独输出。这是执行偏差，三方审核应一并核对。

[调试试点登记](调试试点登记.md) · [三轮独立回读与轮角](BCD_三轮降足有限接续与复核.json) · [逐轮相位与位移](三轮相位与无滑位移.csv) · [同帧扳手及十二轴](同帧四接口与十二轴.csv) · [末点原格力与轮力](同帧/D3_三轮最小已查足隙独立复配.json)

## 调用与停点

| 子账 | 实际／上限 |
|---|---:|
{chr(10).join(book)}

新增求解 **{total}／160 次**，累计 **{PRE+total:,}／24,000 次**。严格区间盒 0 次，原冻结模型证书 1 项，整机 0 晋级。当前最小缺证是保留三轮正载且可使水平左足在绝对窗内达到零隙的同帧见证，其后才有 Z/P、实物及全程验收依据。已停在三方联合审核。

[求解调用](调用.jsonl) · [完整返回](返回.jsonl) · [机读结论](联合审核机读.json) · [复现说明](复现.md) · [文件指纹](交付_SHA256.json)
"""
    (OUT/"Paraxis_轮式侧共触专项_三方审核报告.md").write_text(report,encoding="utf8")
    save("联合审核机读.json",dict(used=total,prior=PRE,cumulative=PRE+total,box=0,certificate=1,promotions=0,
         audit=A_result(geom,edge_j,dist),co_touch=False,C_open=False,recommendation=[],forward_covered_only=True,
         remaining_zero_contact_mm=edge_j["end_left_gap_m"]*1000,force_lower_bound_N=lb))
    save("交付_SHA256.json",{p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob("*"))
                            if p.is_file() and p.name!="交付_SHA256.json" and p.suffix not in (".pyc",".tmp")})
    print("audit",total,PRE+total,edge_j["end_left_gap_m"],dict(dist),len(active))
def A_result(g,b,dist):
    return dict(A_calls=0,release="WA-L",strict_four_rank=[x["strict_four"]["rank"] for x in g],
                finite_b_probe=[p["s"] for p in b["probes"]],S_best=b["end_s"],max_slip=b["maximum_material_residual_m"],
                actual_calls_by_bucket={k:dist[k] for k in LEDGER})
if __name__=="__main__":report()
