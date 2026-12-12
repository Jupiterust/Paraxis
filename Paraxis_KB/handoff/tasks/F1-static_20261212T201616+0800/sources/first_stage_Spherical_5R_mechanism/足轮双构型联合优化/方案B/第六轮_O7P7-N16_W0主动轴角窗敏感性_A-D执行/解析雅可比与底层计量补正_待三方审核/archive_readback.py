"""Build review tables by reading historic bytes only, with no model imports."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent
EXPECTED = {
    "执行持久流水.jsonl": "C5B15BEFF12EF734956976E52DBFC292E6DFB76E976164D17E4902594BFBAD87",
    "落点名义诊断.csv": "29FB88195768D6400819C21784552BA666FF8980A878D00FEA07C803852A61AB",
    "交付指纹.json": "B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09",
}
SIGNED = "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"


def fingerprint(b):
    return dict(bytes=len(b), sha256=hashlib.sha256(b).hexdigest().upper())


def read(path):
    return json.loads(path.read_bytes())


def dump(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf8")


def main():
    permit, = (OLD.parent / "第六轮_任务书待联合审核").glob(
        "*W0主动轴角窗敏感性*右足纵向落点可行域*A-D正式执行任务书*v1.0*待三方签批.md")
    permit_fp = fingerprint(permit.read_bytes())
    assert permit_fp == dict(bytes=32610, sha256=SIGNED)
    anchors = {k: {"expected_sha256": h, "observed": fingerprint((OLD / k).read_bytes())}
               for k, h in EXPECTED.items()}
    assert all(v["observed"]["sha256"] == v["expected_sha256"] for v in anchors.values())
    manifest = read(OLD / "交付指纹.json")
    verified = {}
    for k, expected in manifest.items():
        actual = fingerprint((OLD / k).read_bytes())
        verified[k] = dict(expected=expected, observed=actual, matches=(actual==expected))
    raw_ledger = (OLD / "执行持久流水.jsonl").read_bytes().splitlines(keepends=True)
    journal = [json.loads(r) for r in raw_ledger]
    receipt_path = OLD / "尾段持久回执.json"
    receipt = read(receipt_path)
    tail_i, = [i for i, e in enumerate(journal) if e["event"] == "tail_begin" and
               e["begin_ns"] == receipt["tail_begin_ns"]]
    tail = next(e for e in journal[tail_i:] if e["event"] == "tail_reopened")
    assert fingerprint(receipt_path.read_bytes())["sha256"] == tail["receipt"]
    old_prefix = fingerprint(b"".join(raw_ledger[:tail_i+1]))["sha256"]
    counts = Counter((e["pack"], e["kind"]) for e in journal if e["event"] == "reserve")
    assert counts["B", "geom"] == 11 and not counts["D", "geom"]
    assert not any(k.lower() in ("lp", "root", "solve") for _, k in counts)
    b = {e["key"]: e["id"] for e in journal if e["event"] == "reserve" and
         (e["pack"], e["kind"]) == ("B", "geom")}
    closed = {e["id"] for e in journal if e["event"] == "return" and e["status"] == "success"}
    assert set(b.values()) <= closed
    table = []
    keys = ["F0","F1",*(f"49-{i}" for i in range(9))]
    assert set(keys) == b.keys()
    for key in keys:
        base = read(OLD / f"B_{key}_主几何.json")
        m49 = min(base["arches"]["49"]["nom"])
        m51 = min(base["arches"]["51"]["nom"]) if key == "F1" else ""
        kind = {"F0":"49／51共用回归","F1":"51专用；49/50仅历史对照"}.get(key,"49样点")
        table.append(dict(原槽=key,物理右足X_mm=base["source_key"]["sole"][1][0]*1000.,
                          物理右足Z参考_mm=base["source_key"]["sole"][1][2]*1000.,
                          适用组=kind,原预占ID=b[key],历史49最小名义余量_deg=m49,
                          历史51最小名义余量_deg=m51,历史证据用途="保留原账、逐值及名义诊断",
                          合规可复用="否",如要恢复该组所需原键复跑次数=1))
    with (HERE / "B槽证据与复跑额度.csv").open("w",encoding="utf-8-sig",newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(table[0]))
        out.writeheader()
        out.writerows(table)
    dump(HERE / "原执行证据指纹复核.json", dict(signed_file=str(permit), signed_file_observed=permit_fp,
         separate_immutable_files=anchors, old_manifest_entries=verified,
         old_tail_receipt=fingerprint(receipt_path.read_bytes()), old_tail_prefix_observed=old_prefix, old_tail_prefix_expected=receipt["ledger_before_receipt"],
         old_tail_prefix_verified=(old_prefix==receipt["ledger_before_receipt"]),
         old_operation_counts={f"{p}/{k}": v for (p,k),v in counts.items()}, new_research_calls=0,
         round_solve_used=12523, round_solve_remaining=11477))


if __name__ == "__main__":
    main()
