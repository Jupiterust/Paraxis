"""Archive the authorized D stopping point with no geometry imports."""
from collections import Counter
import json
import os
from pathlib import Path

from meter_d import HERE,OLD,B,LOG,events,log,op,parse,ready,sha,write


def main():
    ready()
    rs=events()
    historic=(B/"B包受监督恢复持久流水.jsonl").read_bytes()
    assert sha(historic)=="F186C54B46667C319CE987F53CBBC5EE4D263EC492E4467DE7F5025B7CAEE77C"
    raw=LOG.read_bytes()
    assert raw.startswith(historic)
    recent=rs[len(historic.splitlines()):]
    assert all(r["pack"]=="D" and r["sub"]=="common" for r in recent)
    slot,=[r for r in recent if r["event"]=="reserve" and r.get("kind")=="D_explicit"]
    assert slot["key"]=="D-F0"
    by_id={r["id"]:r for r in recent if r["event"]=="return"}
    returned=by_id[slot["id"]]
    component=[r for r in recent if r["event"]=="reserve" and r.get("parent_id")==slot["id"]]
    counts=Counter(r["kind"] for r in component)
    errors=[dict(kind=r["kind"],stage=r["stage"],status=by_id[r["id"]]["status"],
                 duration_s=(by_id[r["id"]]["at_ns"]-r["at_ns"])/1e9)
            for r in component]
    assert sum(e["status"]!="success" for e in errors)==1 and errors[-1]["kind"]=="closure_error"
    assert not any(r.get("kind") in ("LP","root") and r["event"]=="reserve" for r in recent)
    assert not any(r["event"] in ("D_raw_lock","D-F0_pass") for r in recent)
    verify_path=HERE/"D原生输入与入口验收.json"
    pre=next(r for r in recent if r["event"]=="D_inputs_pass")
    assert sha(verify_path.read_bytes())==pre["evidence"]
    card=parse(verify_path)
    end=next(r for r in recent if r["event"]=="pack_end" and r["run"]==slot["run"])
    start=next(r for r in recent if r["event"]=="pack_start")
    exit_record=next(r for r in recent if r["event"]=="exit" and r["run"]==slot["run"])
    before_seconds=start["prior_sub_ns"]/1e9
    spent=end["cumulative_ns"]/1e9
    error_evidence=HERE/exit_record["stderr"]
    assert "TypeError: list indices must be integers or slices, not tuple" in error_evidence.read_text("utf8")
    f=dict(status="D-F0 technical stop; one authorized slot consumed; D-F1 never opened",
           slot_reservation=slot,slot_return=returned,subcalls=errors,
           preflight_source_hash=pre["evidence"],preflight_source_count=card["source_count"],
           stopped_empty_pids=card["stopped_pids"],physical_raw_files=0,physical_comparison_files=0,
           initial_D_common_s=before_seconds,D_common_s_before_report=spent,
           authorized_slot_s=120,authorized_common_s=900,
           original_B_signed_hash=sha(historic),stop_stderr=exit_record["stderr"],
           stop_stderr_sha=sha(error_evidence.read_bytes()),new_solve=0,new_C_D_LP=0,
           cumulative_solve=12523,remain=11477,independent_results=0)
    write("D_停点裁定与实测槽账.json",f)
    duration=(returned["at_ns"]-slot["at_ns"])/1e9
    md=f"""# Paraxis W0 · D-F0 独立几何停点报告

**D-F0 技术失败，唯一获准槽已用。D-F1 未启动。** 目前没有可签发的 D 独立几何结论。B 原结项与 49 组封存范围保留。

## 入口和槽计量

原监督器空验完成了逐次预占、回读、超额、封存键和零额度拦截。故意超时的工作进程与子进程均已确认退出。正式入口核验了 43 项任务书直接输入及实际材料、轴线、装配、代理来源，共 **{card['source_count']} 条来源记录**。D 从冻结 O7P7 参数、E0 安装和实体足板材料轮廓取数。按代码顺序，B 同帧主结果在 D 原始文件落盘后才供对照，本槽未到达该步。[原生输入与入口验收](D原生输入与入口验收.json)

D-F0 原槽预占 ID 为 `{slot['id']}`，槽内有效时长 **{duration:.7f} 秒**。D 共用带入 **{before_seconds:.7f} 秒**，实案停点时累计 **{spent:.7f} 秒**；本报告和尾段回执也由原监督器计入。C/D 静力、数值求根和 CAD 均 **0 次**。第六轮累计 **12,523／24,000 次**，余 **11,477 次**。[原始 D 计量流水](D包独立几何持久流水.jsonl) · [机读停点和槽账](D_停点裁定与实测槽账.json) · [尾段回执](尾段持久回执.json)

## 首个失配

四轮 14 mm 偏置更新中的 **8 次**双侧圆交构造、八轴球面闭合、轮与足板材料点、下部代理、左右各 **1 次** N16 曲柄闭合和部件代理均有函数返回记录。后续误差传播读取法向时发生类型错误。`positions()` 将法向封装成 Python 列表 `[n]`；共用的误差传播函数以 `g["norm"][0,i]` 取值，要求 NumPy 批维数组。底层函数返回记录只定位执行进度。D-F0 未保存独立十二轴原量，未完成对 B 的同帧对值，也未生成保守区间。[D 法向封装](entry_d.py:109) · [误差传播入口](entry_d.py:181) · [法向读取约定](../解析雅可比与底层计量补正_待三方审核/B包受监督恢复/closed_error.py:28) · [原错误输出]({exit_record["stderr"]})

如三方另行授权恢复，最小补正范围为统一法向的批维数组契约，并将末帧原始十二轴、轮点和材料点先持久化，再执行误差传播。使用空数据验证该数据接口，并重新验收入口指纹后，才可申请一个替代 D-F0 槽。本次停在已获批准的边界。D-F1、D-49 和两组静力均未启动。
"""
    out=HERE/"联合审核报告.md"
    with out.open("w",encoding="utf8",newline="\n") as fobj:
        fobj.write(md)
        fobj.flush()
        os.fsync(fobj.fileno())
    manifest={}
    for path in sorted(HERE.iterdir()):
        if not path.is_file() or path.name.endswith((".stdout.txt",".stdout.stderr.txt")) or path.name in (
                LOG.name,"交付指纹.json","尾段持久回执.json"):
            continue
        buf=path.read_bytes()
        manifest[path.name]=dict(bytes=len(buf),sha256=sha(buf))
    manifest[error_evidence.name]=dict(bytes=error_evidence.stat().st_size,sha256=f["stop_stderr_sha"])
    write("交付指纹.json",manifest)


if __name__=="__main__":
    with op("D_report","technical stop; no additional geometry"):
        main()
