"""Reconcile the empty-only watchdog timestamps and immutable input fingerprints."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
REJECT=HERE/"入口预检未发出定时终止请求"
TAPE=HERE/"25秒空数据提前终止流水.jsonl"
RECEIPT=HERE/"25秒空数据复验回执.json"


def obj(path):
    return json.loads(path.read_bytes())


def rows(path):
    return [json.loads(line) for line in path.read_bytes().splitlines()]


def fp(path):
    raw=path.read_bytes()
    return dict(bytes=len(raw),sha256=sha256(raw).hexdigest().upper())


def write(path,data):
    with path.open("x",encoding="utf8",newline="\n") as f:
        f.write(data)


def main():
    first=obj(REJECT/RECEIPT.name)
    setup_rows=rows(REJECT/TAPE.name)
    first_counts=Counter(row["event"] for row in setup_rows)
    assert not first["passed"] and first_counts["termination_request"]==0 and first_counts["test_failure"]==1
    receipt=obj(RECEIPT)
    assert receipt["source_fingerprints"]==first["source_fingerprints"]
    for path,digest in receipt["source_fingerprints"].items():
        assert fp(Path(path))==digest
    assert receipt["study_LP"]==receipt["synthetic_LP"]==receipt["actual_corrections"]==receipt["new_poses"]==0
    assert receipt["round_total"]==12526 and receipt["remaining"]==11474
    timeline=rows(TAPE)
    counts=Counter(row["event"] for row in timeline)
    assert counts["test_start"]==1 and counts["termination_request"]<=1
    assert all(a["monotonic_ns"]<=b["monotonic_ns"] for a,b in zip(timeline,timeline[1:]))
    start,=[r for r in timeline if r["event"]=="test_start"]
    assert receipt["original_deadline_ns"]==start["original_deadline_ns"]
    assert start["original_deadline_ns"]-start["monotonic_ns"]==25_000_000_000
    assert start["original_deadline_ns"]-start["planned_request_ns"]==2_000_000_000
    if receipt["passed"]:
        validate_pass(timeline,receipt,counts)
    report(receipt)
    entries={p.relative_to(HERE).as_posix():fp(p) for p in sorted(HERE.rglob("*")) if p.is_file()}
    write(HERE/"交付指纹.json",json.dumps(entries,ensure_ascii=False,indent=2)+"\n")
    assert all(fp(HERE/name)==digest for name,digest in entries.items())
    print("Reply ready. Empty watchdog passed:",receipt["passed"],"verified deliverables:",len(entries))


def validate_pass(timeline,receipt,counts):
    assert counts["termination_request"]==counts["termination_command_return"]==counts["full_tree_exit_confirmed"]==1
    assert not counts["cleanup_after_unconfirmed_test"] and not counts["test_failure"]
    row=lambda kind:next(r for r in timeline if r["event"]==kind)
    init=row("test_start")
    verified=row("all_empty_workers_verified")
    requested=row("termination_request")
    returned=row("termination_command_return")
    done=row("full_tree_exit_confirmed")
    assert returned["code"]==receipt["taskkill_code"]==0
    assert init["planned_request_ns"]<=requested["monotonic_ns"]<=requested["spawn_ack_ns"]<=returned["monotonic_ns"]
    assert returned["monotonic_ns"]<=done["monotonic_ns"]<=init["original_deadline_ns"]
    assert receipt["termination_request_ns"]==requested["monotonic_ns"]
    assert receipt["full_tree_exit_confirmed_ns"]==done["monotonic_ns"]
    assert receipt["confirmation_margin_before_deadline_s"]==(init["original_deadline_ns"]-done["monotonic_ns"])/1e9
    members={str(m["pid"]) for m in verified["all_job_members"]}
    assert members==set(done["wait_handles"]) and all(value==0 for value in done["wait_handles"].values())
    assert len(members)==verified["job"]["active"] and done["job"]["active"]==0
    assert done["confirmed_by_deadline"] and receipt["outcomes"]["solver_started"] is False


def report(receipt):
    text=["# Paraxis · D-Z 关闭回交方案的 25 秒外层时限空数据复验","",
      ("**空数据复验通过。全树退出确认不晚于原 25 秒截止时刻。**" if receipt["passed"] else
       "**空数据复验未通过。原 25 秒期限内的全树退出尚未取得证据。**"),
      "","## 计量及范围","",
      "采用同一监督进程的单调时钟 time.perf_counter_ns，先锁定原 25 秒截止，再安排第 23 秒启动原 taskkill 进程树终止。",
      "本次增加仅用于核验的 Windows Job 枚举与进程句柄检查。空数据工人等待终止，当 Job 活动成员为零且全部登记句柄有信号时，记录全树退出确认。",
      "首轮入口预检发现 Job 实际成员为 6 个，原登记仅有 3 个脚本进程，在发出定时终止请求前停止并清理。原记录另存。验收执行改为枚举全部 Job 成员。",
      "", "[首轮预检原回执](入口预检未发出定时终止请求/25秒空数据复验回执.json)"]
    if receipt["passed"]:
        start=receipt["start_ns"]
        request=receipt["termination_request_ns"]
        acknowledge=receipt["termination_request_spawn_ack_ns"]
        end=receipt["full_tree_exit_confirmed_ns"]
        deadline=receipt["original_deadline_ns"]
        text.extend(["","## 时间戳和全树凭证","",
            "| 事件 | 同一单调时钟（ns） | 自起点（s） |",
            "|---|---:|---:|",
            *[f"| {label} | {value} | {(value-start)/1e9:.9f} |"
              for label,value in (("起点",start),("请求启动终止进程",request),("终止进程已启动",acknowledge),
                ("终止命令已返回",receipt["taskkill_return_ns"]),("确认全树退出",end),("原截止",deadline))],
            "", f"全树退出确认早于截止 **{receipt['confirmation_margin_before_deadline_s']:.9f} 秒**。"
            f"终止命令返回码为 {receipt['taskkill_code']}。"
            f"Job 活动成员由 {receipt['job_before']['active']} 减至 {receipt['job_after']['active']}，"
            "全部保留的进程句柄均确认退出。",
            "本轮走的是提前时间终止路径，未启动求解器或迭代。结果仅覆盖该空数据入口、终止提前量及证据口径。"])
    else:
        text.extend(["",f"停点记录为 {receipt.get('error','没有满足截止验收条件')}。"])
    text.extend(["","替代 D-Z 实案 LP 仍须 JP 单独授权，C-P、D-P 继续封存。",
           "本轮实案与合成 LP、算术校正及新增姿态均为 **0**。数学总账 **12,526／24,000 次**，余 **11,474 次**。提交分析 Agent 1 审核。",
           "", "[空数据回执](25秒空数据复验回执.json) · [单调时钟流水](25秒空数据提前终止流水.jsonl)"])
    write(HERE/"联合审核报告.md","\n".join(text)+"\n")


if __name__=="__main__":
    main()