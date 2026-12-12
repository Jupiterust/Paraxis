"""No model imports. Close the restored B evidence and verify the original prefix."""
from collections import Counter
import csv
from pathlib import Path
import json
import os
from uuid import uuid4

from inventory import HERE, OLD, append_file, event, sha
from recovery_gate import APPROVED, SLOT_CAP, load_ledger, preflight_gate

def geo(key):
    path=HERE/f"B恢复_{key}_主几何.json"
    return json.loads(path.read_bytes()),sha(path.read_bytes())

def main():
    preflight_gate()
    ledger=load_ledger()
    prefix=(OLD/"执行持久流水.jsonl").read_bytes()
    tape=HERE/"B包受监督恢复持久流水.jsonl"
    assert tape.read_bytes().startswith(prefix)
    assert sha(prefix)=="C5B15BEFF12EF734956976E52DBFC292E6DFB76E976164D17E4902594BFBAD87"
    historical=[x for x in ledger if x["event"]=="reserve" and x.get("kind")=="geom" and x["pack"]=="B"]
    physical=[x for x in ledger if x["event"]=="reserve" and x.get("kind")=="geom_recovery"]
    assert len(historical)==11 and [x["key"] for x in physical]==list(APPROVED)
    assert physical[0]["authorization"]=="original_same_key_retry"
    assert all(x["authorization"]=="additional_signed_key" for x in physical[1:])
    tail_prefix=len(prefix.splitlines())
    assert not any(x.get("kind") in ("LP","root","geom") and x["event"]=="reserve" for x in ledger[tail_prefix:])
    assert all(x["pack"]=="B" for x in ledger[tail_prefix:])
    assert not any(x["event"]=="meter_fault" for x in ledger[tail_prefix:])
    returned={x["id"]:x for x in ledger if x["event"]=="return"}
    formula_rows=[]
    data={}
    evidence={}
    for booked in physical:
        k=booked["key"]; b=booked["id"]
        assert returned[b]["status"]=="success"
        pending=booked["deadline_ns"]-returned[b]["at_ns"]
        assert pending>0
        subcalls=[x for x in ledger if x["event"]=="reserve" and x.get("parent_id")==b]
        assert Counter(x["kind"] for x in subcalls)==Counter(SLOT_CAP)
        assert all(x["at_ns"] < returned[x["id"]]["at_ns"] <= returned[b]["at_ns"] and
                   returned[x["id"]]["status"]=="success" for x in subcalls)
        result,digest=geo(k)
        ready,=[x for x in ledger if x["event"]=="slot_result_locked" and x["key"]==k]
        assert ready["evidence"]==digest and ready["gate"]==result["gate"]
        ref=result["ref_difference"]
        result["guarded_hard_clearance_status"]="no recorded unrelated hard rejection"
        data[k]=result
        evidence[k]=dict(outer_id=b, duration_s=(returned[b]["at_ns"]-booked["at_ns"])/1e9,
                         source_sha=booked["source_sha"], key_sha=booked["physical_key_sha"],
                         result_sha256=digest, geometry_calls=dict(Counter(x["kind"] for x in subcalls)))
        mm=1000*result["source_key"]["sole"][1][0]
        formula_rows.append(dict(key=k,right_foot_x_mm=mm,
             right_foot_Ez_mm=1000*result["source_key"]["sole"][1][2],slot_id=b,
             duration_s=evidence[k]["duration_s"],
             upper_control_axis=result["axes"][min(range(8),key=lambda i:result["arches"]["49"]["nom"][i])],
             lo49_deg=result["arches"]["49"]["min_interval"][0],hi49_deg=result["arches"]["49"]["min_interval"][1],
             lo50_deg=result["arches"]["50"]["min_interval"][0],hi50_deg=result["arches"]["50"]["min_interval"][1],
             lo51_deg=result["arches"]["51"]["min_interval"][0],hi51_deg=result["arches"]["51"]["min_interval"][1],
             min_wheel_lower_mm=1000*min(result["verified_wheel_lower_m"].values()),
             theta_min_margin_deg=result["theta_window_guarded_min_deg"],original_regression=ref,
             unrelated_geometry_issues=result["hard_other"]))
    f0=data["F0"];f1=data["F1"]
    assert f0["gate"] and f0["arches"]["49"]["angle_ok"] and f1["gate"] and f1["arches"]["51"]["angle_ok"]
    grid=formula_rows[2:]
    assert all(r["hi49_deg"]<0 for r in grid)
    assert min(x["min_wheel_lower_mm"] for x in formula_rows)>0
    best=max(grid,key=lambda z:z["hi49_deg"])
    segments=[dict(lo=x["key"],hi=y["key"],d_mm=[x["right_foot_x_mm"],y["right_foot_x_mm"]],
                   status="区段未决",basis="端点有符号角区间。未建立全段分支、导数及代理特征界。", new_geometries=0)
              for x,y in zip(grid,grid[1:])]
    with (HERE/"B恢复_逐槽窗口与净空.csv").open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(formula_rows[0]))
        writer.writeheader()
        writer.writerows(formula_rows)
        f.flush()
        os.fsync(f.fileno())
    append_file("B恢复_八区段与双组裁定.json",dict(sections=segments, selected49=None,
                best_discrete_49=best, F1_51="B主几何入窗；D独核与静力未开", evidence=evidence))
    baseline=next(r["cumulative_ns"] for r in ledger[:tail_prefix] if r["event"]=="pack_end" and r["pack"]=="B")
    restored=[r["cumulative_ns"] for r in ledger if r["event"]=="pack_end" and r["pack"]=="B"][-1]
    authority=json.loads((HERE/"正式入口空验与导入放行.json").read_bytes())
    resolved=json.loads((HERE/"REST双侧冻结基准.json").read_bytes())
    faults=[r for r in ledger[tail_prefix:] if r["event"]=="exit" and r["code"] and not r["termination"]]
    fmt=lambda row,win:"／".join(f"{x:+.9f}°" for x in row["arches"][str(win)]["min_interval"])
    report=f"""# Paraxis W0 主动轴角窗敏感性 · B 包恢复联合审核报告

**F0 回归通过。+16 mm F1 通过 ±51° 的 B 主几何，±49° 主基准九个落点均明确超窗。** ±49° 没有入选落点。±51° 仍待 D 独立几何和同姿配载审查。专项停在 B。

## 输入与正式入口

- 双侧 \`REST\` 取历史 \`N0372/800_parallel\`。世界坐标为 X 前、Y 横、Z 上，物理腿侧顺序 L、R。矩阵列为 C→E、负有向腿面法向及其叉积。载荷运行用的双侧 float64 数据 {resolved['exact_payload_bytes']} 字节，SHA-256 为 \`{resolved['exact_payload_sha256']}\`。独立铰心 CSV 重建的 12 位规范摘要同 F0、F1 历史刚体变换反解均一致，最大差 **{max(x['max_entry_difference'] for x in resolved['archived_pose_checks'].values()):.3e}**。[REST 来源及原件指纹](REST双侧冻结基准.json)
- \`SPRING\` 的 397 mm 归档系数为 **{resolved['spring_397_coefficients'][0]:.12f}／{resolved['spring_397_coefficients'][1]:.12f}**，实际导入初始化值吻合，旧弹性信号按已冻结主动踝链处理。\`old.poses()\` 两份文件均在实际导入流水中核对。预检截获 \`read_designs()\` 的隐式五杆重建。最终入口使用第五轮 B2 已归档的 450 mm N0372 基准行，复核杆长和布置字段与未换算源记录一致。项目模块原件保持原样。
- 原监督器先通过空数据复验，再在其子进程中加载最终入口。已登记 **{authority['direct_count']} 项直接输入、{len(authority['transmitted'])} 项实际传递依赖和调用别名**。空预占的重复、差分和零额访问已拦截。故意超时的工作进程和子进程均验证退出。带指纹的共同 E0 接口缓存供各实案槽读取。早期预检共有 {len(faults)} 次非超时中断，均保留原记录，实案槽在最终入口放行前为 0 次。[入口放行和依赖表](正式入口空验与导入放行.json)

## 同帧主几何

| 物理键 | 49° 八腿轴最小余量下／上界 | 51° 八腿轴最小余量下／上界 | 结论 |
|---|---:|---:|---|
| F0 | {fmt(f0,49)} | {fmt(f0,51)} | 原姿态回归通过，开始共用 B 依赖 |
| F1 · +16 mm | {fmt(f1,49)} | {fmt(f1,51)} | 49°和历史50°均超窗，51° 同姿 B 入窗 |
| 49-2 · 约 +5 mm | {best['lo49_deg']:+.9f}°／{best['hi49_deg']:+.9f}° | — | 49° 九点中最接近入窗，仍明确超窗 |

F0 八腿轴、θ、N16 曲柄和足面旋转对归档的最大差分别为 **{f0['ref_difference']['l']:.3e}°、{f0['ref_difference']['t']:.3e}°、{f0['ref_difference']['n']:.3e}°、{f0['ref_difference']['r']:.3e}**。原足印、原轴序和 N16 外向轴符号、E0 参考与原支通过。四轮对地最小净空保守下界为 **{1000*min(f0['verified_wheel_lower_m'].values()):.6f} mm**。[F0 同帧主几何](B恢复_F0_主几何.json)

F1 控制腿轴 **R_M1={f1['original_angles'][4]:+.12f}°**，R_M4={f1['original_angles'][7]:+.12f}°，在相同姿态下分列 49°、按历史顺序复判的 50° 和 51°。F1 最小四轮正隙下界 **{1000*min(f1['verified_wheel_lower_m'].values()):.6f} mm**。逐帧 JSON 保存有效足板、原轮点、曲柄原支与代理结果。各窗口只作用于八腿轴。当前样点未报告新增独立硬行失配，实机止挡、控制器限位及几何代理对应的承力实体保持原证据等级。[F1 同帧主几何](B恢复_F1_主几何.json)

每次用末次返回点的闭式圆交和 14 mm 偏置收缩界传播闭环残差。逐轴角度及轮高区间使用局部解析界，旧统一误差垫仅存档。九点各有带符号的判退界，八段缺少整段分支、导数和代理最近特征界，全部记 **区段未决**。[逐槽窗口及净空](B恢复_逐槽窗口与净空.csv) · [八段与双组裁定](B恢复_八区段与双组裁定.json)

## 调用账与审核停点

原 **11 次**为名义诊断。F0 使用原唯一技术恢复槽，F1 和 49-0…49-8 各用 1 个新增授权槽。本次 11 个实案键各执行一次，B 包全期 **22 次**。每槽实测见 CSV。每次归档 8 次闭式足端反求、8 次双侧五杆、8 次复用代理算术、1 次解析状态及左右各一次 N16 反代与代理。原 B 时钟带入 **{baseline/1e9:.7f} 秒**，本合卷开始前 B 累计 **{restored/1e9:.7f} 秒**，合卷与尾段收据另有外层实测。[完整恢复流水](B包受监督恢复持久流水.jsonl) · [监督尾段回执](尾段持久回执.json)

本专项新增数值求根、C/D LP、D 独立几何和 CAD 均 **0 次**，累计数学求解 **12,523／24,000**、剩余 **11,477**。原 B 归档和原清单保留，历史合卷 stdout 从 0 增至 133 字节的例外单独留档。当前只提交三方审核。原冻结模型证书 1 项，整机 0 晋级。
"""
    temp=HERE/"联合审核报告.md"
    with temp.open("w",encoding="utf8",newline="\n") as f:
        f.write(report)
        f.flush(); os.fsync(f.fileno())
    keep={}
    for path in sorted(HERE.iterdir()):
        if not path.is_file() or path.name.endswith((".stdout.txt",".stdout.stderr.txt")) or path.name in (
                "B包受监督恢复持久流水.jsonl","交付指纹.json","尾段持久回执.json"):
            continue
        blob=path.read_bytes()
        keep[path.name]=dict(bytes=len(blob),sha256=sha(blob))
    append_file("交付指纹.json",keep)

if __name__=="__main__":
    token=uuid4().hex
    event("reserve",kind="report_recovery",id=token,key="close B")
    flag="success"
    try:
        main()
    except BaseException as exc:
        flag=f"{type(exc).__name__}: {exc}"
        raise
    finally:
        event("return",kind="report_recovery",id=token,status=flag)
