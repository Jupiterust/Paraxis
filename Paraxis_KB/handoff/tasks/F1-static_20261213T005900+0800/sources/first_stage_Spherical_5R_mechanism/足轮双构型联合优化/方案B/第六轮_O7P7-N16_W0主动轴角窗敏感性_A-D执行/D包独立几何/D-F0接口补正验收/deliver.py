"""Close the repair review without importing a geometry path."""
from collections import Counter
import ctypes
from ctypes import wintypes
from difflib import unified_diff
import os

from meter_d import HERE,ARCHIVE,LOG,events,op,parse,sha,write

OLD_DIGESTS={
    "交付指纹.json":"33EAE7545856D998E490D576DC0F8A3C5D62E8A6F6F783C4EA3C6F7FD2893EA1",
    "D包独立几何持久流水.jsonl":"EBEE0C866EF66160B68CED7782FA926428340EB33F523F57C000EBC6B1571935",
    "尾段持久回执.json":"91EFE587A3244E727EAC87D073AB7559FA4E90C2FEEF6A87D659FC9EAF6BED73",
}


def exited(pid):
    k=ctypes.WinDLL("kernel32",use_last_error=True)
    k.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD]
    k.OpenProcess.restype=wintypes.HANDLE
    k.WaitForSingleObject.argtypes=[wintypes.HANDLE,wintypes.DWORD]
    k.WaitForSingleObject.restype=wintypes.DWORD
    k.CloseHandle.argtypes=[wintypes.HANDLE]
    h=k.OpenProcess(0x00100000,False,pid)
    if not h:
        return ctypes.get_last_error()==87
    try:
        return k.WaitForSingleObject(h,0)==0
    finally:
        k.CloseHandle(h)


def output(name,text):
    with (HERE/name).open("w",encoding="utf8",newline="\n") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())


def main():
    archive={name:sha((ARCHIVE/name).read_bytes()) for name in OLD_DIGESTS}
    assert archive==OLD_DIGESTS
    original=parse(ARCHIVE/"交付指纹.json")
    for name,match in original.items():
        b=(ARCHIVE/name).read_bytes()
        assert match==dict(bytes=len(b),sha256=sha(b)),name
    old=(ARCHIVE/"D包独立几何持久流水.jsonl").read_bytes()
    assert LOG.read_bytes().startswith(old)
    rows=events()[len(old.splitlines()):]
    assert all(r["pack"]=="D" and r["sub"]=="common" for r in rows)
    assert not any(r["event"] in ("D_raw_lock","D-F0_pass","D-F1_pass","D_inputs_pass","meter_fault") for r in rows)
    rsv=[r for r in rows if r["event"]=="reserve"]
    counters=Counter(r["kind"] for r in rsv)
    assert set(counters).isdisjoint({"D_explicit","LP","root"}) and counters["D_empty"]==5
    returned={r["id"]:r for r in rows if r["event"] in ("return","aborted_reserved")}
    assert all(r["id"] in returned for r in rsv if r["kind"]!="D_repair_report")
    test_children,=[r for r in rows if r["event"]=="D_repair_dummy_child"]
    timeout=next(r for r in rows if r["event"]=="exit" and r["run"]==test_children["run"])
    assert timeout["termination"]["code"]==0
    pids=[timeout["pid"],test_children["child_pid"]]
    assert all(exited(p) for p in pids)
    dry_row,=[r for r in rows if r["event"]=="D_repair_dry_pass"]
    syn_row,=[r for r in rows if r["event"]=="D_repair_synthetic_pass"]
    assert dry_row["versions"]==syn_row["versions"]==test_children["versions"]
    assert all(sha((HERE/f).read_bytes())==x for f,x in syn_row["versions"].items())
    syn_file=HERE/"D接口合成数据验收.json"
    dry_file=HERE/"D接口空数据验收.json"
    assert sha(syn_file.read_bytes())==syn_row["sha256"] and sha(dry_file.read_bytes())==dry_row["sha256"]
    syn=parse(syn_file)
    primary=syn["numerical_consumer_success"]
    expected=syn["expected_consumer_error"]
    for card in (primary,expected):
        path=HERE/card["raw_file"]
        assert sha(path.read_bytes())==card["raw_sha256"]==card["readback_after_execution_sha256"]
        payload=parse(path)
        assert payload["geometry_passed"] is False and payload["synthetic"] is True
        assert len(payload["twelve_axis_deg"])==12 and len(payload["wheels"])==4 and len(payload["material_world"])==2
    assert primary["consumed_shape"]==expected["consumed_shape"]==[1,2,3]
    assert len(syn["invalid_schema_denials"])==5
    initial=next(r["prior_sub_ns"] for r in rows if r["event"]=="pack_start")
    before=[r["cumulative_ns"] for r in rows if r["event"]=="pack_end"][-1]
    failure=next(r for r in rows if r["event"]=="D_synthetic_error_blocked")
    rets=[dict(run=r["run"],elapsed_s=r["elapsed_s"],code=r["code"],
               intentional_timeout=r["run"]==test_children["run"]) for r in rows if r["event"]=="exit"]
    write("D接口补正计量与指纹.json",dict(prior_D_common_s=initial/1e9,D_common_before_report_s=before/1e9,
             repair_before_report_s=(before-initial)/1e9,kind_counts_before_receipt=dict(counters),
             expected_error_lock=failure,watchdog_processes=pids,watchdog_signed_exit=timeout["termination"]["code"],
             worker_returns=rets,historical_unchanged=archive,original_manifest_verified=len(original),
             preserved_D_F0_original_slot="7198dff5ae804469ab73afbcbb0b0a70",
             new_D_geometries=0,new_roots=0,new_LP=0,new_CAD=0,round_6_used=12523,round_6_remaining=11477))
    change=[]
    for name,new in (("entry_d.py","entry_d_candidate.py"),("independent_geometry.py","independent_geometry.py"),
                     ("meter_d.py","meter_d.py")):
        before_code=(ARCHIVE/name).read_text(encoding="utf8").splitlines(keepends=True)
        after_code=(HERE/new).read_text(encoding="utf8").splitlines(keepends=True)
        change.extend(unified_diff(before_code,after_code,fromfile=f"archive/{name}",tofile=new))
    new=(HERE/"d_handoff.py").read_text(encoding="utf8").splitlines(keepends=True)
    change.extend(unified_diff([],new,fromfile="/dev/null",tofile="d_handoff.py"))
    output("D-F0接口补正.diff","".join(change))
    output("联合审核报告.md",f"""# Paraxis W0 · D-F0 接口补正与合成验收

**空数据与合成数据验收通过，提交分析 Agent 1 和 JP 审核。** 本次使用 0 个实案显式几何槽。原 D-F0 实案失败和调用账保留，替代 D-F0 仍待单独授权。D-F1、D-49 和配载入口关闭。

## 生产交接的补正

候选入口在独立圆交结果中登记物理侧别。误差函数接收的法向为 float64 数组，形状 **(1, 2, 3)**，轴序为批次、物理 L／R、世界 X／Y／Z。缺侧、重复、调换、错误维度或非有限数均拒绝。原误差公式及几何构造式保留，未用原姿态试算。[法向契约](d_handoff.py) · [入口差异](D-F0接口补正.diff)

将十二轴数值及顺序、下部／N16 分支、机身姿态、足印、足板和轮材料点先写盘、刷盘和复开核对 SHA-256，再预占误差传播子调用。B 对照仍在误差传播之后。原量记录始终标记 geometry_passed=false，正式几何通过仅能由后续独立裁定产生。当前候选入口禁用实案发布。[候选入口](entry_d_candidate.py)

## 合成验收

| 用例 | 结果 |
|---|---|
| 空预占和边界 | 验证逐条落盘回读、失败计数保留、重复或超额拦截。D-F0、D-F1、D-49、求根、LP、差分和旧几何入口无权启动。 |
| 空数据超时 | 原监督器终止测试工作进程和子进程，复核两者均退出。已预占操作记为中止，未退账。 |
| 不同的左右法向 | 原误差函数消费 (1, 2, 3)，精确核对 [0,0] 为左侧、[0,1] 为右侧。两侧都产生有限的误差界。 |
| 故意触发传播错误 | 用有限但过大的闭环残差触发原函数的收缩界异常。已经锁定的十二轴、分支、足印及足板和轮材料点仍按同一 SHA-256 回读，原量通过标记为 false，无正式通过事件。 |
| 五个不合规输入 | 缺侧、重复侧、侧别倒置、维度错误、非有限法向均在数据接口拒绝。 |

故障合成原量 SHA-256 为 {expected['raw_sha256']}。正常合成也保留明确的合成标签，未形成项目真实几何见证。[空数据验收](D接口空数据验收.json) · [合成验收与读回指纹](D接口合成数据验收.json) · [传播失败合成原量](合成传播失败_独立原始几何.json)

## 调用账

原 D 交付清单 **{len(original)} 项**复核一致，原 D-F0 的失败槽继续计账。本次 D 共用时钟带入 **{initial/1e9:.7f} 秒**，在合卷前累计 **{before/1e9:.7f} 秒**，本报告和尾段由原监督器计入。新增实案几何、数值求根、配载 LP 及 CAD 均为 **0 次**。第六轮仍为 **12,523／24,000 次**，余 **11,477 次**。[计量与指纹](D接口补正计量与指纹.json) · [补正流水](D-F0接口补正持久流水.jsonl) · [尾段回执](尾段持久回执.json)
""")
    manifest={}
    for p in sorted(HERE.iterdir()):
        if not p.is_file() or p.name.endswith((".stdout.txt",".stdout.stderr.txt")) or p.name in (
                LOG.name,"交付指纹.json","尾段持久回执.json"):
            continue
        b=p.read_bytes()
        manifest[p.name]=dict(bytes=len(b),sha256=sha(b))
    write("交付指纹.json",manifest)


if __name__=="__main__":
    with op("D_repair_report","synthetic acceptance only"):
        main()
