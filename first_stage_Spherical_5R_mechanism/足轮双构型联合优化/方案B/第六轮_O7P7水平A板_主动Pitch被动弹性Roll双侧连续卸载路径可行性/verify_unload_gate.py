"""Validate the archived signed run without solving or editing historical inputs."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8-sig"))


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def journal(name):
    return [json.loads(line) for line in (ROOT / name).read_text(encoding="utf-8-sig").splitlines()]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


registration = read("执行登记与输入指纹.json")
versions = read("诊断中断及续跑版本.json")
checked_manifests = 0
for filename, digest in registration["dependencies"].items():
    path = Path(filename)
    if path.name == "unload_path_gate.py":
        assert sha(ROOT / "unload_path_gate_首轮源快照.py") == digest == versions["first_source_sha256"]
        assert sha(ROOT / path.name) == versions["revised_source_sha256"]
    else:
        assert sha(path) == digest, path
    if path.name.endswith("_SHA256.json"):
        members = json.loads(path.read_text(encoding="utf-8-sig"))
        checked_manifests += len(members)
        for relative, member_sha in members.items():
            assert sha(path.parent / relative) == member_sha, relative
assert checked_manifests == sum(registration["register_sha_counts"])

book = read("专项验收与总账.json")
calls, returns = journal("调用.jsonl"), journal("返回.jsonl")
assert len(calls) == len(returns) == book["used"] == 31
for idx, (call, result) in enumerate(zip(calls, returns), 1):
    assert call["id"] == idx and all(result[k] == v for k, v in call.items())
assert Counter(r["pack"] for r in returns) == {"B": 10, "D": 21}
assert Counter(str(r["status"]) for r in returns) == book["solver_return_counts"]
assert book["prior"] + book["used"] == book["cumulative"] == 11733
assert not book["C_started"] and book["robot_promoted"] == 0

samples = rows("B_逐帧双侧验收矩阵.csv")
index = rows("逐侧源帧派生帧及法向份额索引.csv")
intervals = rows("相邻区间覆盖与格力变动.csv")
assert len(index) == 130 and len(samples) == 14 and len(intervals) == 128
assert len({r["target_pose_frame_id"] for r in index}) == 130
assert all(r["verified_interior"] == "False" for r in intervals)
for side in "LR":
    paired = {int(r["i"]): int(r["exact_status"]) for r in samples if r["side"] == side}
    assert paired == {0: 0, 1: 2, 16: 2, 32: 2, 48: 2, 63: 2, 64: 0}
    assert len(next(r["not_tested"] for r in book["sample_result"] if r["side"] == side)) == 58

exact = {r["pressure_vector_key"]: r for r in samples if r["exact_status"] == "0"}
diagnostic = {r["pressure_vector_key"]: r for r in rows("D_失败样点与独立缺矩复核.csv")}
certificates = read("D_失败诊断与原始证书.json")
assert len(exact) == 4 and len(diagnostic) == len(certificates) == 20
for r in certificates:
    key = r["pressure_vector_key"]
    gap = float(diagnostic[key]["minimum_gap_Nm"])
    lower = r["analytical_lower"]["lower_bound_Linf_Roll_Nm"]
    assert lower > registration["roll_tolerance_Nm"]
    assert abs(gap - lower) < 1e-10

metadata = read("逐材料格配载索引.json")
assert set(metadata) == set(exact) | set(diagnostic)
facets = np.deg2rad(np.arange(8) * 45)
normals = np.column_stack([np.cos(facets), np.sin(facets)])
with np.load(ROOT / "逐材料格有效面积坐标和三向反力.npz", allow_pickle=False) as data:
    area = data["cell_effective_area_mm2_each_foot"]
    assert len(area) == 720
    for key, r in {**exact, **diagnostic}.items():
        ids = data[key + "_grid_global_0based"]
        force = data[key + "_force_world_N"]
        cell_area = area[ids % len(area)]
        assert len(force) == metadata[key]["point_count"] == len(ids) == 1440
        assert metadata[key]["frame_id"] == r["frame_id"]
        assert np.min(force[:, 2]) > -1e-7
        assert np.max(np.abs(force[cell_area == 0]), initial=0.0) < 1e-7
        press = np.divide(force[:, 2] * 1000, cell_area, out=np.zeros(len(ids)), where=cell_area > 0)
        bearing = force[:, 2] > 1e-7
        polygon_capacity = .45 * np.cos(np.pi / 8) * force[bearing, 2]
        utilization = np.max(force[bearing, :2] @ normals.T, axis=1) / polygon_capacity
        assert abs(press.max() - float(r["pressure_peak_kPa"])) < 1e-6
        assert abs(utilization.max() - float(r["friction_facet_fraction"])) < 1e-7
        calculated = np.array([force[ids < 720].sum(0), force[ids >= 720].sum(0)])
        assert np.max(np.abs(calculated - json.loads(r["checked_world_force_N"]))) < 1e-5
        if key in exact:
            assert float(r["Roll_max_error_Nm"]) <= registration["roll_tolerance_Nm"]
            if key.startswith("064"):
                unloaded = np.argmin(calculated[:, 2])
                assert np.max(np.abs(force[ids // 720 == unloaded])) < 1e-7
    for suffix in ("_force_world_N", "_points_world_m", "_grid_global_0based"):
        assert np.array_equal(data["000_L_A_replay" + suffix], data["000_R_A_replay" + suffix])

print(f"Verified {checked_manifests} historical manifest members, 31 paired calls, 14 sample outcomes and 24 contact witnesses. Solver calls: 0.")
