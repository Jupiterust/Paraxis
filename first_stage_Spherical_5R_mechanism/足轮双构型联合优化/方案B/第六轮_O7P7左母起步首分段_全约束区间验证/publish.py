"""Publish coverage, limiting constraints, and both counters for the signed scope."""
from collections import Counter
import csv
import json
from pathlib import Path

import cert_data as d
import packages as p
import run_boxes as r
from cert_data import OUT,iv,enclosure


def cm_check(a,C):
    e=[d.enclosure_round_trip(v["lo_hi"]) for v in a["physical"][:6]]
    cm=[iv.mpf([min(x["CoM_m"][j][0] for x in C),max(x["CoM_m"][j][1] for x in C)]) for j in range(3)]
    about_cm=p.S(tuple(e[3:]),p.X(tuple(cm),tuple(e[:3])))
    limit=max(d.mxabs(x) for x in about_cm)
    return dict(passed=limit<=1e-6,moment_residual_Nm_about_CoM=p.enclosures(about_cm),moment_abs_upper_Nm_about_CoM=limit,
                formula="e_M_CoM=e_M_0-CoM×e_F, propagation from previously proven A and C bounds",
                CoM_union_m=p.enclosures(cm))


def csv_table(name,rows):
    columns=list(dict.fromkeys(k for x in rows for k in x))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in row.items()})


def cover_map(x):
    records={v["id"]:v for v in x}
    return {k:[records[j] for j in d.read(OUT/(k+"_覆盖结论.json"))["closed_leaves"]] for k in ("A","B","C")}


def coverage(pack,name,unit,bound,cap,locator,boxes=None):
    return dict(package=pack,constraint=name,unit=unit,strict_verified=True,closed_cover=[0,.5],
                certified_bound=bound,threshold=cap,limiting_location=locator,certificate_box_ids=boxes)


def publish():
    original=d.journal()
    c0=cover_map(original)
    aa=c0["A"][0]
    bb=c0["B"][0]
    cc=c0["C"]
    dd=d.read(OUT/"D_独立复核与公共边界.json")
    assert dd["passed"] and all(r.cover(xs) for xs in c0.values())
    prior=[x for x in original if x.get("label")=="关于质心的组合矩残差二次移矩界"]
    if not prior:
        cm=d.logging("D","关于质心的组合矩残差二次移矩界",(0.,.5),0,256,lambda:cm_check(aa,cc))
    else:
        cm=prior[0]
    assert cm["passed"]
    points=[c["id"] for c in cc]
    allrows=[]
    for x in aa["physical"]:
        allrows.append(coverage("A",x["key"],x["unit"],x["lo_hi"],[-x["limit"],x["limit"]],aa["t"],[aa["id"]]))
    for j in range(3):
        allrows.append(coverage("D",("Mx_CoM","My_CoM","Mz_CoM")[j],"N·m",cm["moment_residual_Nm_about_CoM"][j],
             [-1e-6,1e-6],[0,.5],[cm["id"]]))
    for key, name in (("normal_min_N","实材格法向非负"),("pressure_margin_min_N","实材格80 kPa限压"),
                      ("friction_min_N","μ=0.45内接摩擦面")):
        item=bb[key]
        allrows.append(coverage("B",name,"N",item["interval"],"余量≥0",item,[bb["id"]]))
    for v in bb["CoP_all_edges"]:
        allrows.append(coverage("B",f'{v["side"]} CoP {v["edge"]}',"N·mm",v["margin_Nmm"],"5 mm留边加权余量≥0",bb["t"],[bb["id"]]))
    allrows.append(coverage("B","48个无材料格三向力","N","严格零","恒等为零","端点有理式及K对应行",[bb["id"]]))
    for item in bb["actual_load"]:
        allrows.append(coverage("B",item["physical_side"]+"实际正载","N",item["Fz_N"],">0","逐格法向和",[bb["id"]]))
    allrows.append(coverage("B","物理右足逐格法向总和的导数","N/单位t",bb["actual_load"][1]["derivative_N_per_t"],"<0",bb["t"],[bb["id"]]))
    allrows.append(coverage("C","严格闭环根、Yaw锁定与水平足印","-","沿前序唯一根参数化","固定装配分支",dd["geometry_unique_root_source"],points))
    for j,sl in enumerate("LR"):
        legs=[(rec,rec["per_leg"][j]) for rec in cc]
        def add_row(field,idx,name,unit,cap,margin):
            v=[(rec,leg[field] if idx is None else leg[field][idx]) for rec,leg in legs]
            whole=[min(x[1][0] for x in v),max(x[1][1] for x in v)]
            tight=min(v,key=lambda x:margin(x[1]))[0]
            allrows.append(coverage("C",f"{sl} {name}",unit,whole,cap,tight["t"],points))
        add_row("Pitch_Nm",None,"踝Pitch","N·m",[-16,16],lambda a:16-max(map(abs,a)))
        add_row("Yaw_reaction_on_CPE_Nm",None,"CPE端Yaw反力","N·m","记录范围，实体承载另审",lambda a:-max(map(abs,a)))
        for prefix,field,unit in (("F","E_wrench_force_N","N"),("M","E_wrench_moment_Nm","N·m")):
            for k,ax in enumerate("XYZ"):
                add_row(field,k,"E接口"+prefix+ax,unit,"记录范围，实体承载另审",lambda a:-max(map(abs,a)))
        for k in range(4):
            add_row("legs_Nm",k,f"M{k+1}腿轴","N·m",[-11.16,11.16],lambda a:11.16-max(map(abs,a)))
            add_row("active_angles_deg",k,f"M{k+1}主动角","°",[-49,49],lambda a:49-max(map(abs,a)))
        for k,wh in enumerate(("主轮","辅轮")):
            add_row("theta_deg",k,f"G{k+1} theta","°",[80,100],lambda a:min(a[0]-80,100-a[1]))
            add_row("wheel_clear_mm",k,wh+"离地","mm",">0",lambda a:a[0])
    csv_table("逐约束闭区间覆盖矩阵.csv",allrows)
    d.save("逐约束闭区间覆盖矩阵.json",allrows)
    allseq=d.journal()
    counts=Counter(z["pack"] for z in allseq)
    assert counts=={"A":2,"B":1,"C":15,"D":13}
    tally=dict(optimization_calls=0,prior_optimization=d.START,cumulative_optimization=d.START,optimization_limit=24000,
               interval_total=len(allseq),interval_total_limit=256,by_package=dict(counts),package_caps=d.CAP,
               max_depth=max(x["depth"] for x in allseq),precision_bits=sorted({x["precision_bits"] for x in allseq}),
               sealed_scope="000_L 起步第 0 段 t∈[0,1/2]",
               full_interval_pass=True,unresolved_intervals=[],robot_promoted=0,stop="提交三方联合审核")
    d.save("专项验收与双账.json",tally)
    print(tally,flush=True)


if __name__=="__main__":
    publish()
