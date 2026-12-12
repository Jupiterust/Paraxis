"""Independent checks of the first-gate deliverables. CSV, JSON and hashes only."""
import csv
from collections import defaultdict
import hashlib
import json
from math import isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANUAL = Path("E:/Paraxis/LUMOS_关节模组产品手册20261022_1.pdf")
MANUAL_HASH = "b3d2225694cb88d239fab9f1b587a8dc8f1b7d8c2500a161850c72955cfa158e"
ACTUATOR = "Pitch_net_actuator_output_Nm"
SOURCE = "01_130节点260物理足侧同帧需求.csv"
OUT = "第一关验收总账.json"
MANIFEST = "专项交付_SHA256.json"


def read_csv(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def read_json(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8-sig"))


def save_json(name, values):
    (ROOT / name).write_text(json.dumps(values, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def almost(actual, expect, tol=1e-8):
    assert isclose(float(actual), expect, abs_tol=tol, rel_tol=0), (actual, expect)


def main():
    pins = read_json("签批与归档指纹.json")
    for name, digest in pins["inputs"].items():
        assert sha(Path(name)) == digest, name
    assert MANUAL.stat().st_size == 15911912 and sha(MANUAL) == MANUAL_HASH
    rows = read_csv(SOURCE)
    keys = list((r["direction"], int(r["node"]), r["physical_leg"]) for r in rows)
    expected = {(d, n, f) for d in "LR" for n in range(65) for f in "LR"}
    assert len(keys) == 260 and set(keys) == expected
    by_key = dict(zip(keys, rows))
    pairs = defaultdict(list)
    for r in rows:
        assert all(r[k] for k in ("allocation_file", "force_file", "force_key", "geometry_file", "geometry_key", "version"))
        pairs[r["direction"], int(r["node"])].append(r)
    assert len(pairs) == 130
    for pair in pairs.values():
        assert pair[0]["geometry_key"] == pair[1]["geometry_key"]
        assert pair[0]["all_eight_leg_torque_Nm"] == pair[1]["all_eight_leg_torque_Nm"]
        almost(sum(float(r["normal_Fz_N"]) for r in pair), 147.15)
        for r in pair:
            assert len(json.loads(r["Roll_Pitch_Yaw_axes_world"])) == 3
    for d, other in ("LR", "RL"):
        support, unloaded = by_key[d, 64, d], by_key[d, 64, other]
        almost(support["normal_Fz_N"], 147.15)
        almost(support[ACTUATOR], -15.84121141270918)
        almost(support["mirror_Roll_demand_Nm"], -3.09889093496667)
        almost(support["mirror_Roll_deg"], 10.4849453740739)
        almost(support["leg_margin_Nm"], .1677326942827)
        almost(unloaded["normal_Fz_N"], 0.)
        almost(unloaded[ACTUATOR], .03692851094451)
        assert not unloaded["local_CoP_edge_mm"]
        almost(by_key[d, 63, other]["local_CoP_edge_mm"], 5.)
        for leg in "LR":
            almost(by_key[d, 0, leg]["normal_Fz_N"], 73.575)
    ci = [r for r in read_csv("01_优先与边界工况.csv") if r["version"] == "063固定分载最大CoP_CI"]
    assert len(ci) == 4 and len({(r["direction"],r["physical_leg"]) for r in ci}) == 4
    for r in ci:
        assert int(r["node"]) == 63
        if r["direction"] != r["physical_leg"]:
            almost(r["local_CoP_edge_mm"], 50., tol=1e-6)
    extremes = read_csv("01_工作角域及极值同帧组合.csv")
    assert len(extremes) == 96
    for r in extremes:
        want = min if r["extremum"] == "最小" else max
        v = want(float(k[r["quantity"]]) for k in rows
                 if (k["direction"], k["physical_leg"]) == (r["direction"], r["physical_leg"]))
        almost(r["value"], v)
    rates = read_csv("01_逐相邻节点_每单位路径参数角位移.csv")
    assert len(rates) == 256
    roll_velocity = [float(r["local_Roll_axis_deg_per_s"]) for r in rates]
    pitch_velocity = [float(r["local_Pitch_axis_deg_per_s"]) for r in rates]
    for r in read_csv("01_450mm水平四轮孤立证据.csv"):
        almost(r["local_foot_clearance_mm"], 21.779030974820575)
        almost(r["clearance_deficit_39_mm"], 17.220969025179425)
        almost(r["A_plate_main_wheel_gap_mm"], .535)
        almost(json.loads(r["A_force_N"])[2], 20.706804695496714)
        almost(json.loads(r["physical_RPY_deg"])[1], -58.185986317017424)
    assert len(read_csv("01_450mm水平四轮孤立证据.csv")) == 2
    doc = read_json("01_严格E0_R1双向与左母首段证书范围.json")
    assert "t∈[0,1/2]" in doc["scope"] and doc["historic_nodes_retained"]
    assert {p["orientation"] for p in doc["point_enclosures"]} == {"L", "R"}
    old_parts = read_csv("03_AA2原比较质量逐件账.csv")
    almost(sum(float(r["kg"]) for r in old_parts), .87)
    almost(sum(float(r["kg"]) for r in old_parts if r["part"].startswith("Pitch")), .425)
    stats = read_json("需求验收与账.json")
    assert stats["new_optimizations"] == 0 and stats["cumulative"] == 11931
    assert stats["continuous_certificate_count"] == 1 and stats["robot_promotions"] == 0
    assert not list(ROOT.glob("*调用*.jsonl"))
    peak_axis_direction = max(rows, key=lambda r: float(r[ACTUATOR]))
    max_pair = max(sum(abs(float(r[ACTUATOR])) for r in pair) for pair in pairs.values())
    save_json(OUT, {
        "gate": "第一关 v1.0",
        "status": "交付齐备，提交三方审核，下一关未启动",
        "verification": "普通 CSV、JSON、SHA256 和直接代数，未调用求解器",
        "signed_task_bytes": pins["task_bytes"],
        "signed_task_sha256": pins["task_sha256"],
        "pinned_input_files_unchanged": len(pins["inputs"]),
        "manufacturer_manual": {"path": MANUAL.as_posix(), "sha256": MANUAL_HASH, "pages_used": [3, 11]},
        "nodes": len(pairs),
        "physical_witness_rows": len(rows),
        "critical_063_CI_rows": len(ci),
        "adjacent_rates_per_archived_s": len(rates),
        "physical_roll_deg_per_s_range": [min(roll_velocity), max(roll_velocity)],
        "pitch_deg_per_s_range": [min(pitch_velocity), max(pitch_velocity)],
        "pitch_positive_max_frame": peak_axis_direction["frame_id"],
        "pitch_positive_max_side": peak_axis_direction["physical_leg"],
        "pitch_positive_max_Nm": float(peak_axis_direction[ACTUATOR]),
        "same_node_two_pitch_sum_abs_max_Nm": max_pair,
        "recommendations_for_later_CAD_review": 1,
        "candidate": "LUMOS LM-P-6013-30 直装 Pitch + 共用被动 Roll",
        "power_scope": "项目负责人指定 6S 转稳定 24 V 端电压，电源升压技术细节另议",
        "continuous_holding_capacity_at_stable_24V": "待测",
        "new_solves": 0,
        "cumulative_solves": 11931,
        "total_cap": 24000,
        "archived_continuous_certificate": "1 项，左母000→001前半段",
        "robot_promotions": 0
    })
    files = {p.name: sha(p) for p in sorted(ROOT.iterdir()) if p.is_file() and p.name != MANIFEST}
    save_json(MANIFEST, files)
    print(f"{len(pins['inputs'])} frozen inputs verified, {len(pairs)} poses, {len(rows)} side witnesses, {len(files)} file hashes.")


if __name__ == "__main__":
    main()

