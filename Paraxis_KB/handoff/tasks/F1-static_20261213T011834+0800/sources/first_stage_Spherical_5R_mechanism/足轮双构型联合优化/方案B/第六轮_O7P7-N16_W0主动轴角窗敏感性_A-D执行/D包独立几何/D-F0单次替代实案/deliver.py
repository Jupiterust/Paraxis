"""Seal the one-slot replacement record without importing the geometry entry."""
from collections import Counter
import csv
import os

from meter_d import ARCHIVE,B,HERE,LOG,AUTH,PREDECESSOR,CAP,events,op,parse,sha,write
from release_registry import REPAIR,REPAIR_MANIFEST,REPAIR_TAPE,register


def checked(name,digest):
    data=(HERE/name).read_bytes()
    assert sha(data)==digest,name
    return parse(HERE/name)


def output(name,body):
    with (HERE/name).open("w",encoding="utf8",newline="\n") as f:
        f.write(body)
        f.flush()
        os.fsync(f.fileno())


def main():
    base=(REPAIR/"D-F0接口补正持久流水.jsonl").read_bytes()
    assert sha(base)==REPAIR_TAPE and LOG.read_bytes().startswith(base)
    original=(ARCHIVE/"D包独立几何持久流水.jsonl").read_bytes()
    assert base.startswith(original)
    rows=events()
    r=rows[len(base.splitlines()):]
    assert all(x["pack"]=="D" and x["sub"]=="common" for x in r)
    assert not any(x["event"] in ("D-F1_pass","meter_fault") for x in r)
    assert not any(x["event"]=="reserve" and x.get("kind") in ("LP","root") for x in r)
    prev,=[x for x in rows if x["event"]=="reserve" and x.get("id")==PREDECESSOR]
    assert prev["key"]=="D-F0"
    failed,=[x for x in rows if x["event"]=="return" and x.get("id")==PREDECESSOR]
    assert failed["status"].startswith("TypeError:")
    one,=[x for x in r if x["event"]=="reserve" and x.get("kind")=="D_explicit"]
    assert one["key"]=="D-F0" and one["replaces"]==PREDECESSOR and one["authorization_sha256"]==AUTH
    returned={x["id"]:x for x in r if x["event"] in ("return","aborted_reserved")}
    slot=one["id"]
    completed=returned[slot]
    sub=[x for x in r if x["event"]=="reserve" and x.get("parent_id")==slot]
    spent=(completed["at_ns"]-one["at_ns"])/1e9
    assert spent<=120 and Counter(x["kind"] for x in sub)==Counter(CAP)
    lock,=[x for x in r if x["event"]=="D_raw_lock" and x.get("parent_id")==slot]
    err,=[x for x in sub if x["kind"]=="closure_error"]
    compare,=[x for x in r if x["event"]=="D_replacement_B_compared_after_raw"]
    reg,=[x for x in r if x["event"]=="D_replacement_registered"]
    registered=checked("D替代正式入口指纹登记.json",reg["evidence"])
    assert register()==registered
    inp,=[x for x in r if x["event"]=="D_replacement_inputs_pass"]
    certify=checked("D原生输入与入口验收.json",inp["evidence"])
    assert inp["evidence"]==one["input_sha"] and certify["versions"]==registered["active"]
    assert lock["at_ns"] < err["at_ns"] < returned[err["id"]]["at_ns"] < compare["at_ns"] < completed["at_ns"]
    assert all(returned[x["id"]]["status"]=="success" for x in sub)
    raw=checked(lock["raw_file"],lock["raw_sha256"])
    assert raw["geometry_passed"] is False and raw["synthetic"] is False and len(raw["twelve_axis_deg"])==12
    certified,=[x for x in r if x["event"]=="D-F0_pass"]
    v=checked("D-F0_独核裁定.json",certified["evidence"])
    assert v["passed"] and not v["issues"] and v["raw_sha256"]==lock["raw_sha256"]
    assert completed["status"]=="success"
    cum=next(x["cumulative_ns"]/1e9 for x in r if x["event"]=="pack_end" and x["run"]==one["run"])
    prior=next(x["prior_sub_ns"]/1e9 for x in r if x["event"]=="pack_start")
    assert prior==26.4591172 and cum<900
    base_ok=parse(REPAIR/"交付指纹.json")
    assert sha((REPAIR/"交付指纹.json").read_bytes())==REPAIR_MANIFEST
    for n,z in base_ok.items():
        b=(REPAIR/n).read_bytes()
        assert z==dict(bytes=len(b),sha256=sha(b))
    clock=dict(authorization_sha256=AUTH,previous_charge=PREDECESSOR,replacement_reserve=one,
               replacement_return=completed,slot_wall_s=spent,preceding_common_s=prior,
               common_after_geometry_s=cum,common_cap_s=900,slot_cap_s=120,
               c_d_lp=0,numerical_roots=0,new_cad=0,new_pose_keys=0,
               count_D_replacement=1,count_D_old_failed=1,round_solve_total=12523,remaining=11477,
               raw_lock=lock,error_reserve=err,error_return=returned[err["id"]],B_compare=compare,
               final_pass=certified,preflight=inp,raw_sha256=lock["raw_sha256"])
    write("D-F0替代槽计量账.json",clock)
    with (HERE/"D-F0十二轴与角窗.csv").open("w",encoding="utf-8-sig",newline="") as f:
        table=csv.writer(f)
        table.writerow(["轴","有符号角_deg","49下界_deg","49上界_deg","50下界_deg","50上界_deg",
                        "51下界_deg","51上界_deg"])
        for n,(axis,value) in enumerate(zip(raw["twelve_axis_order"],raw["twelve_axis_deg"])):
            interval=[v["axis_margin"][str(w)][k][n] for w in (49,50,51) for k in ("lo","hi")] if n<8 else [""]*6
            table.writerow([axis,value,*interval])
        f.flush()
        os.fsync(f.fileno())
    q=v["comparison"]
    w=v["axis_margin"]["49"]["min_interval"]
    z=raw["physical_sole_gap_m"]
    report=f"""# Paraxis W0 · D-F0 单次替代独立几何联合审核

**冻结 F0 原键的替代 D-F0 独立几何通过。** 结论覆盖悬空起点的同帧几何与原数学窗。D-F1 和静力配载仍关闭。

## 正式入口和独立重建

在原监督器的 D 共用时钟下登记了正式入口、修订计量器、监督器、共同误差函数和经审定的原量交接代码。正式入口空验通过逐次预占、重复及超额拦截、封存键与实案启动保护。空超时的工作进程和子进程均复核退出。冻结来源共 **{inp['source_count']} 项**，其中包括 43 项原执行稿直接输入。使用 F0 原轴线、E0 安装变换、原材料点与原闭式装配分支独立重建。B 结果仅在 D 原量落盘、指纹复开及误差传播后读取。[正式入口登记](D替代正式入口指纹登记.json) · [空数据与来源验收](D原生输入与入口验收.json)

## 同帧裁定

| 指标 | 替代 D-F0 结果 |
|---|---:|
| ±49° 最小保守余量，控制轴 R_M4 | [{w[0]:+.9f}, {w[1]:+.9f}]° |
| 原 θ 窗最小余量下界 | {v['theta_guarded_margin_deg']:.9f}° |
| 四轮最小对地净空下界 | {1000*v['min_wheel_gap_lower_m']:.6f} mm |
| 左／右足实际足板最低点 | {1000*z[0]:.6f}／{1000*z[1]:.6f} mm |
| 对 B 八腿轴／θ／四曲柄最大差 | {q['leg_deg']:.3e}／{q['theta_deg']:.3e}／{q['n16_deg']:.3e}° |
| 对 B 足板／轮材料点最大差 | {q['material_m']:.3e}／{q['wheel_contact_points_m']:.3e} m |

原下部支链和 N16 双侧装配支、轴序、左足印及共同几何约束通过。独立原量 SHA-256 为 {lock['raw_sha256']}。原量证据文件保留其锁定时的未裁定状态，正式通过结论单独落在独核裁定文件。八腿轴逐轴保留原 49°、历史 50°与 51°数学比较；四条 N16 曲柄轴沿物理外向轴及 E0 零位独立记录。当前几何对照未补证实机止挡、控制限位或完整实体运动。[独立原量](D-F0_独立原始几何.json) · [独核裁定](D-F0_独核裁定.json) · [十二轴表](D-F0十二轴与角窗.csv)

## 调用账及停点

原失败槽 {PREDECESSOR} 照计。新槽 {slot} 只执行一次，用时 **{spent:.7f} 秒**，在 120 秒上限内。D 共用原 **{prior:.7f} 秒**带入，实案及其入口验收完成时累计 **{cum:.7f} 秒**；合卷及尾段回执另由原监督器计入。D-F1、D-49、两组 LP、数值求根和 CAD 新增 **0 次**。数学总账仍为 **12,523／24,000 次**，余 **11,477 次**。停在分析 Agent 1 与 JP 审核。[替代槽计量账](D-F0替代槽计量账.json) · [持久流水](D-F0替代槽持久流水.jsonl) · [尾段回执](尾段持久回执.json)
"""
    output("联合审核报告.md",report)
    manifest={}
    for p in sorted(HERE.iterdir()):
        if p.is_file() and not p.name.endswith((".stdout.txt",".stdout.stderr.txt")) and p.name not in (
                LOG.name,"交付指纹.json","尾段持久回执.json"):
            b=p.read_bytes()
            manifest[p.name]=dict(bytes=len(b),sha256=sha(b))
    write("交付指纹.json",manifest)

if __name__=="__main__":
    with op("D_replacement_report","close after one F0; no other calculation"):
        main()
