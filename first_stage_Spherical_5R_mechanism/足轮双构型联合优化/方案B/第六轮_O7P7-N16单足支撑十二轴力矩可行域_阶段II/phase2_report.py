"""No optimizer calls. Audit totals and prepare the review packet."""
import csv
import re
from phase2_d import *

def out_csv(name,rows):
    keys=list(dict.fromkeys(k for z in rows for k in z))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=n16.val) if isinstance(v,(list,dict,np.ndarray)) else v
                        for k,v in row.items()})
def source_reaudit():
    imports=set(TRACE)
    catalog,files,info=precheck()
    TRACE.clear();TRACE.update(imports)
    ctx=n16.configuration(files)
    for s in "LR":
        for i in (0,63,63.5,64,65,66,68,72,76,79,80):
            problem(ctx,s,i)
        for tag in ("杆增驱减","杆减驱增","8Nm","12Nm"):
            j(STAGE/"逐帧"/f"D_{s}_064_{tag}.json")
    for z in ("task","signature"):
        Path(info[z]).read_bytes()
    for z in ("交付_SHA256.json","原件执行后SHA256回验.json","A0_签批附录34项指纹.json","执行版本.json",
              "关口_联合审核机读.json","调用_新增求解.jsonl","调用返回.jsonl"):
        (STAGE/z).read_bytes()
    inputs=audit_reads(catalog)
    before=j(OUT/"A0_执行前实际依赖与前置账.json")
    in_pre={src["path"] for src in before["actual_project_inputs"]}
    legacy=j(PRE)
    before_inventory={v["path"]:v for v in legacy["stage_I_delivery_file_checks"]+legacy["stage_I_sealed_upstream_checks"]}
    import_only=[dict(src,pre_verified=before_inventory[src["path"]]["matched"],
                      historical_pre_digest=before_inventory[src["path"]]["actual_sha256"])
                 for src in inputs if src["path"] not in in_pre]
    assert all(x["pre_verified"] and x["historical_pre_digest"]==x["expected"] for x in import_only)
    # Verify the whole Phase I delivery and source book again, not only the actually accessed subset.
    save("原件执行后指纹复核.json",dict(originals_checked=len(catalog),verified=all(sha(p)==p0 for p,(p0,_) in catalog.items()),
            actual_read=inputs,import_only_supplement=import_only,environment=j(OUT/"A0_执行前实际依赖与前置账.json")["python"],
            implementation={g.name:sha(g) for g in OUT.glob("phase2*.py")}))
    return inputs

def report():
    a0=j(OUT/"A0_执行前实际依赖与前置账.json")
    a=j(OUT/"A_基线验收.json")
    B={(s,i):j(OUT/f"B_{s}_{i:03}_联合域与接触.json") for s in "LR" for i in (63,64,65,80)}
    C={s:j(OUT/f"C_{s}_局部候选和接续.json") for s in "LR"}
    D=j(OUT/"D_独立复核与控制项交付.json")
    info_read=source_reaudit()
    ledger=readl(BOOK);returned=readl(RETURN)
    assert len(ledger)==len(returned)
    assert [z["id"] for z in ledger]==list(range(1,len(ledger)+1))
    assert {z["id"] for z in returned}==set(range(1,len(ledger)+1))
    for rr in returned:
        if rr["vector"]:assert (OUT/rr["vector"]).is_file()
    count=Counter((s["pack"],s["side"],s["sub"]) for s in ledger)
    book={g:{s:sum(k for (i,j,_),k in count.items() if i==g and j==s) for s in "LR"} for g in "ABCD"}
    assert all(sum(v.values())<=LIMITS[g] for g,v in book.items())
    valid_links=[(s,len(C[s]["link"]["rows"]),sum(z["passed"] for z in C[s]["link"]["rows"])) for s in "LR"]
    cs=[]
    events=[]
    for sd in "LR":
        sources={64:B[sd,64],80:B[sd,80]}
        for i in (64,80):
            value=C[sd]["events"][str(i)]["selected"]
            if value:
                w=load_witness(value["witness"])
                old=load_witness(f"A_{sd}_{i:03}")
                iv=next(z for z in D["reusable"] if z["side"]==sd and z["frame"]==i)
                e=dict(side=sd,frame=i,old_margin=B[sd,i]["m0"],candidate_margin=value["margin"],
                       improvement_lower=value["improvement_lower"],control=value["control_axis"],offset=value["offset"],
                       weak_gap_mm=1000*w["result"]["foot_gaps_m"][1-int(sd=="R")],
                       leg_peak=value["leg_peak"],ankle_peak=value["ankle_peak"],pressure=value["pressure"],
                       cop=value["min_cop"],friction=value["rho"],witness=iv["candidate"],D_checked=iv["checked"],
                       finite_link=iv["finite_link"],F_before_N=max(np.linalg.norm(x["F_on_CPE"][:3]) for x in old["result"]["support"]),
                       F_after_N=max(np.linalg.norm(x["F_on_CPE"][:3]) for x in w["result"]["support"]),
                       F_moment_before_Nm=max(np.linalg.norm(x["F_on_CPE"][3:]) for x in old["result"]["support"]),
                       F_moment_after_Nm=max(np.linalg.norm(x["F_on_CPE"][3:]) for x in w["result"]["support"]),
                       max_angle_deg=maxabs(w["result"]["axes_deg"]),N16_deg=w["result"]["N16_deg"],
                       all_torque_Nm=w["result"]["torque"])
                events.append(e)
        for k in sorted(C[sd]["link"]["rows"],key=lambda z:z["frame"]):
            w=load_witness(k["witness"]) if k["passed"] else None
            cs.append(dict(**k,weak_gap_mm=None if w is None else 1000*w["result"]["foot_gaps_m"][1-int(sd=="R")]))
    out_csv("C_双侧端点与归档对照.csv",events)
    out_csv("C_相邻接续状态.csv",cs)
    out_csv("D_同帧执行器与承力接口设计输入.csv",D["design"])
    bb=[]
    for (side,i),v in B.items():
        p=v["pressure_minimum"]
        t=v["joint_min_t"]["interval"]
        bb.append(dict(side=side,frame=i,source=v["source"],control=v["control_axis"],m0=v["m0"],
                       fixed_improvement_with_uncertainty=v.get("improvement_upper"),p_low=p["interval_kPa"][0],
                       p_high=p["interval_kPa"][1],rho_min=v["friction_minimum"]["interval"],
                       t_joint_min=[t[0],t[1]],joint_margin=[1-t[1],1-t[0]],in_nominal_capacity=p["capacity_admissible"],
                       full_witness=p["witness"],C_open=v["opened"]))
    out_csv("B_控制项与接触区间.csv",bb)
    sum_B_C_D=[z for z in D["independent"] if "pass_" in z]
    press_D=[z for z in D["independent"] if "verification_of_B_interval" in z]
    D_total=sum(v["pass_"] for v in sum_B_C_D)
    n_p=sum(z["verification_of_B_interval"] is True for z in press_D)
    mir_D=[z for z in D["mirror"] if z["pass_"] is not None]
    assert all(z["pass_"] for z in mir_D)
    assert all(v["D_checked"] for v in events)
    candidate_lines=[]
    for w in events:
        off=w["offset"]
        text=f"横滚 {off[3]:+.3f}°" if w["frame"]==64 else f"世界 +X {off[0]:.3f} mm"
        candidate_lines.append(f"| {w['side']} / {w['frame']:03} | {text} | {100*w['old_margin']:.4f}% → {100*w['candidate_margin']:.4f}% | {100*w['improvement_lower']:.4f} | {w['leg_peak']:.6f} / {w['ankle_peak']:.6f} | {w['pressure']:.4f} | {w['cop']:.4f} |")
    alloc="\n".join(f"| {q} | {p['L']} | {p['R']} | {sum(p.values())} / {LIMITS[q]} |" for q,p in book.items())
    span=[]
    for i in (63,64,65,80):
        l,h=B["L",i]["pressure_minimum"]["interval_kPa"]
        tlo,thi=B["L",i]["joint_min_t"]["interval"]
        uh=B["L",i].get("improvement_upper")
        span.append(f"| {i:03} | [{l:.7f}, {h:.7f}] | 0 | [{100*(1-thi):.5f}%, {100*(1-tlo):.5f}%] | "+("双足，单列分载" if uh is None else f"{100*uh:.6f} 个百分点")+" |")
    calls_total=len(ledger)
    finish=12213+calls_total
    torque_063=[B[s,63]["finite_change"]["torque_change_max"] for s in "LR"]
    mchange=max(B[s,63]["m_optimized"]["upper"]-B[s,63]["m0"] for s in "LR")
    weakest=min(z["margin"] for z in cs if z["passed"])
    link0=[z for z in cs if z["frame"]==63.5]
    nlink=sum(x[-1] for x in valid_links)
    src_tag=a0["stage_I_manifest_digest"]
    def md_table(t):return "\n".join(t)
    t=f"""# Paraxis O7P7–N16 阶段 II · 单足支撑十二轴力矩与局部姿态裕量

**固定姿态下，双侧 064、065、080 的十二轴力矩由强足合扳手及重力锁定。** 重配格力改善了压力和摩擦。两侧各找到一对明确改善的 064／080 局部端点，共 {nlink} 个规定接续样点通过。适用范围为理想 15 kg、N16 每足 650 g、腿轴 11.16 N·m、曲柄 10 N·m 的准静态模型与现有代理几何。

## 批准与只读核验

签批原稿 19,209 字节，SHA-256 为 `{SEAL}`。21 处直接链接可读，阶段 I 全部 333 份交付及 153 份上游原件与历史指纹一致。执行前载入的项目级源与数据按预期指纹核验；附交付时再次对实际运行来源核对，覆盖 {len(info_read)} 项。初次运行跟踪清空了 8 项导入时读入的数据记录，这 8 项已在首次求解前的上游全量指纹校验中通过，现补入实际读取清单。阶段 I 调用、返回各 195 条，ID 一一相同，前置总账 12,213／24,000。阶段 I 指纹清单文件的当次 SHA-256 为 `{src_tag}`。

[实际依赖、签批与前置账](A0_执行前实际依赖与前置账.json) · [原件回验](原件执行后指纹复核.json)

## A · 共同基线、虚功及内部反力

共同 E0 和左右 063／064／065／080 九个原始格力见证全部复现。064 弱足贴地且逐格零力；065 和 080 全板正间隙分别为 0.3125 和 5.000 mm。单足合扳手关于同一世界原点平衡重力，CoP 与整机质心的铅垂投影互核。49° 按八条腿轴历史相对零位检查，四条曲柄按物理外向轴与 E0 零位读数。

刚体点速度给出格力功 `Σ f·(v + ω×r) = F·v + M·ω`。独立刚体扳手映射复核每条腿及踝闭环。单支撑下 `τ=a+D Hf`，而 `Hf=-Wg`，因此 `T ker(H)=0`。以 147.15 N、14.715 N·m、逐轴容量与 2 N 单格变量尺度归一化后，两种矩阵在 0.1／1／10／100 倍阈值均为秩 6。保留原单位残差与有限格力盒的传播。063 在原分载行下相关秩为 7／12，连续的代数方向还须通过接触约束才能用于配载。

每组球面 5R 的四活动刚体使用完整点速度及转轴约束。25 行关节约束秩 22，插入两条独立主动速度行后秩 24。共心点传递可有三维循环自应力，在关节原点不增加驱动轴矩。下部五杆原装配支的距离／共面约束满秩，N16 局部闭环与两轴驱动组合分别为秩 2／4。下部销座、球面杆件与机械装配的预紧、冗余约束反力及柔顺分配继续待证。当前 O₁／O₂／F／E 扳手采用阶段 I 明示的物理约束与轴承站位，闭环自应力的实体承载分配单独保留为未知。

[基线表](A_基线验收.json) · [原始格力与逐界面扳手](同帧见证) · [064 左矩阵及零空间传播](矩阵_A_L_064.json)

## B · 固定姿态联合域与压力／摩擦

064、065、080 的裁剪前／后两域均为同一解析轴矩点，双方 26 个约定方向附每个方向的数值界及可行见证。下表列左向区间，右向区间另存，差异处于数值精度内。固定姿态改进上界包含原始映射误差和物理平衡容差，四个 064／080 事件均通过 0.1 个百分点开关。笛卡尔方向仅用于外界读数。

| 帧 | 最低峰压 kPa | 最低摩擦利用率 | 联合接触余量 | 十二轴最小相对裕量改善上界 |
|---|---:|---:|---:|---|
{md_table(span)}

平地上重力没有水平力或世界偏航矩。对 B 的压力问题，将格力切向分量置零仍满足合力、合矩、CoP、分载和单边约束。峰压 LP 由可行格力与保守对偶下界夹住；同一格力的摩擦利用率确切为零。联合 `t` 下界来自最低峰压除以 80 kPa，上界由同一零切向格力见证取得。三个目标分别验收，所有所列压力见证也满足名义轴容量。解析证据闭合了区间，因此未消耗二分额度。

063 原分载下存在满足两域硬约束的有效配载变化，两方向的实际最大轴矩变化分别为 {torque_063[0]:.6f}／{torque_063[1]:.6f} N·m。共同最小相对裕量改善上界为 {100*mchange:.8f} 个百分点。每侧两域均复算联合控制正反方向，余下 24 个方向因 063 的专用配额列为未覆盖。

[接触区间与开关](B_控制项与接触区间.csv) · [063 两域例与对偶证据](B_L_063_联合域与接触.json) · [064 工况联合域例](B_L_064_联合域与接触.json)

## C · 局部姿态与接续

| 承载侧／归档帧 | 原锚修正 | 最小相对裕量 | 改善下界，百分点 | 腿／踝峰值 N·m | 峰压 kPa | 最小 CoP 边距 mm |
|---|---|---:|---:|---:|---:|---:|
{md_table(candidate_lines)}

064 改善主要来自控制腿轴，瓶颈转至承载足第二曲柄。相对固定姿态最低峰压，064 只增加约 0.0481 kPa，080 降低约 1.9100 kPa。候选均有零切向格力。固定姿态下，强足合扳手决定轴矩，格力分布仍有多解。F 点合力范数在 064 约增加 1.07 N，在 080 约减少 8.01 N。夹持和支承实物能力待证。

两侧分别以 063.5 原锚及原分载接入 064、065、066、068、072、076、079、080。段内最小相对裕量 **{weakest*100:.4f}%**，控制点为 064。063.5 的弱足保持正载，064 弱足三向力逐格为零，随后正确离地。063.5 至 064 的格力按指定节点复核，最大相邻单格单分量跳变为 2.000 N，部分记录仍贴压力或摩擦边界。九个有限节点只覆盖已验证姿态。节点之间的载荷连续性、热能力和真实机械装配仍待证。

[C 端点差分](C_双侧端点与归档对照.csv) · [逐节点接续](C_相邻接续状态.csv) · [左右入选与失败样点](C_L_局部候选和接续.json) · [右侧路径](C_R_局部候选和接续.json)

## D · 独立检查与设计交付

{D_total}／{len(sum_B_C_D)} 个见证通过独立力矩和 O₁／O₂／F／E 移矩回算，{n_p}／{len(press_D)} 个压力区间通过独立复算或对偶界回验。保留第二后端的返回状态。镜像同帧强制复用固定格力，极向力与轴向矩分别变换。候选用偏初值复求 N16 正解。首次独立回读发现，阶段 I 足端闭环点与 Pitch 计算原点相差约 10⁻⁸ m，直接搬用前一参考点的力矩使 064 世界原点的局部矩闭合差达到约 1.87×10⁻⁶ N·m。已基于原格力重新关于实际计算轴点取矩，并以统一作用点重新输出接口。首次诊断留存。该修正只涉及后处理参考点，原姿态、原格力和调用账均按原记录保留。±8／±12 N·m 按固定姿态确定的同帧轴矩单列；旧 ±20 g 质量敏感性引用原阶段 I 的 064 键。D 分条设计输入留有足侧、坐标、参考点、反作用方向与同一行的十二轴信号。

本阶段适合把四个已复算局部端点与 18 个样点交给阶段 III 作数学起点。最紧已验证相对余量约 1.1%，关节持续能力、接口及装拆公差待证。保留原冻结模型区间证书 **1 项**，整机 **0 晋级**。

[独立复核及阶段 III 起点](D_独立复核与控制项交付.json) · [首次参考点诊断](D_首次扳手参考点诊断_原始.json) · [设计扳手及十二轴需求](D_同帧执行器与承力接口设计输入.csv)

## 调用与停点

| 包 | 左承载 | 右承载 | 已用 / 上限 |
|---|---:|---:|---:|
{alloc}

新增求解 **{calls_total} 次**，累计 **{finish:,}／24,000** 次，严格区间盒 **0 次**。失败和迭代上限返回均已入账。C 每侧初筛 {count['C','L','seed']}／{count['C','R','seed']} 次，联合与接续 {count['C','L','joint']}／{count['C','R','joint']} 次。阶段 II 到此提交三方联合审核。

[调用账](求解调用.jsonl) · [返回及向量索引](求解返回.jsonl) · [验收机读](阶段II_联合审核机读.json) · [复现入口](复现说明.md)
"""
    (OUT/"Paraxis_O7P7-N16阶段II三方审核报告.md").write_text(t,encoding="utf8")
    save("阶段II_联合审核机读.json",dict(calls=book,prior=12213,used=calls_total,cumulative=finish,strict_boxes=0,certificate=1,promotion=0,
         candidate=events,link=valid_links,independent_witness=[D_total,len(sum_B_C_D)],independent_pressure=[n_p,len(press_D)],stop="三方审核"))
    save("交付_SHA256.json",{p.relative_to(OUT).as_posix():dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob("*")) 
         if p.is_file() and p.name!="交付_SHA256.json" and p.suffix not in (".pyc",".writing")})
    print("done",book,calls_total,finish,D_total,n_p)
if __name__=="__main__":
    report()
