"""Signed frozen-pose normal split study, with a zero-solve analytic gate."""
from pathlib import Path
import csv
import sys

import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
PRIOR = ROOT / "第六轮_O7P7水平A板_主动Pitch被动弹性Roll双侧连续卸载路径可行性"
sys.path.insert(0, str(PRIOR))
import unload_path_gate as old

TASKS = ROOT / "第六轮_任务书待联合审核"
STEM = "Paraxis_O7P7水平A板冻结姿态与共用Roll弹性下的双足法向分载反求"
TASK = TASKS / (STEM + "_正式执行任务书_v1.0_待三方签批.md")
SIGN = TASKS / (STEM + "_v1.0_三方签批记录.md")
SEAL = "dc1211e2c94ed3eaed924a28f541b2ba107b16ecc6350920cfccc9499d1595f0"
START = 11733
LIMIT = {"A": 0, "B": 12, "C": 12, "D": 8}
TOTAL, EPS = old.TOTAL, old.EQ
sha, read, now = old.sha, old.read, old.now


def save(name, data):
    old.save(name, data)


def signed_inputs():
    assert sha(TASK) == SEAL and SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert "执行前累计 11,733" in SIGN.read_text(encoding="utf-8-sig")
    prior_manifest = PRIOR / "专项交付_SHA256.json"
    for name, digest in read(prior_manifest).items():
        assert sha(PRIOR / name) == digest, name
    book = read(PRIOR / "专项验收与总账.json")
    assert book["cumulative"] == START and book["robot_promoted"] == 0
    dep = read(PRIOR / "执行登记与输入指纹.json")
    files = {str(TASK): sha(TASK), str(SIGN): sha(SIGN), str(prior_manifest): sha(prior_manifest)}
    for name, digest in dep["dependencies"].items():
        path = Path(name)
        if path == PRIOR / "unload_path_gate.py":
            path = PRIOR / "unload_path_gate_首轮源快照.py"
        assert sha(path) == digest, name
        files[str(path)] = digest
        if name.endswith("_SHA256.json"):
            for member, item_sha in read(path).items():
                assert sha(path.parent / member) == item_sha, member
    save("输入与签批指纹.json", dict(task_sha256=SEAL, sign_sha256=sha(SIGN), dependencies=files,
         prior=START, budgets=LIMIT, python=sys.version, numpy=np.__version__, scipy=old.scipy.__version__,
         b_Nm=old.BP, k_Nm_rad=old.KP, W_N=TOTAL, per_axis_roll_tol_Nm=EPS, timestamp=now()))
    raw = read(old.PATH)["proof"]["rows"][:65]
    ex = read(old.EX)["paths"]["L"]["selected"][:65]
    return old.Study(raw, ex)


def replay_priority(study, s, archived, data):
    key = archived["pressure_vector_key"]
    cells = data[key + "_grid_global_0based"]
    forces = data[key + "_force_world_N"]
    points = data[key + "_points_world_m"]
    assert np.array_equal(cells, s["ids"])
    assert np.max(np.abs(points - [v[3] for v in s["mat"]["points"]])) < 1e-8
    x = np.r_[forces.ravel(), np.max(np.abs(archived["leg_net_Nm"]))]
    result = study.stats(s, x)
    assert result["force_residual_N"] < 1e-5 and result["moment_residual_Nm"] < 1e-6
    assert abs(result["Roll_max_error_Nm"] - archived["Roll_max_error_Nm"]) < 1e-9
    return {k: v for k, v in result.items() if k not in
            ("contact_world_m", "world_contact_force_N", "contact_global_id")}


def analytic(study, i, side, archive, cells):
    s = study.frame(i, side)
    assert not s["stop"] and np.min(s["desired"]) > 0
    st = s["st"]
    original = study.analytic(s)
    saved = archive[i, side]
    playback = replay_priority(study, s, saved, cells)
    for name in ("actual_total_CoM_y_m", "gravity_Roll_difference_Nm", "identity_max_coeff_error",
                 "signed_difference_of_residuals_Nm", "signed_required_mirror_L_minus_R_Nm"):
        assert abs(original[name] - saved["analytical_lower"][name]) < 1e-9, name
    piv = st["base"][:, 0]
    axis = st["axes"][:, 0]
    yz = piv[:, 1]
    d = yz[0] - yz[1]
    constant = original["gravity_Roll_difference_Nm"] + TOTAL * (yz[1] - original["actual_total_CoM_y_m"])
    target = original["elastic_mirror_L_minus_R_Nm"]
    # The world X identity also uses Y force and the gravity moment about the stored CoM.
    axis_error = float(np.max(abs(axis - [1, 0, 0])))
    height_error = float(abs(piv[0, 2] - piv[1, 2]))
    assert axis_error < 1e-8 and height_error < 1e-8
    if abs(d) <= np.finfo(float).eps:
        return dict(i=i, side=side, frame_id=s["key"], mode="分载不可辨识" if abs(target-constant)<=2*EPS else "退化无解",
                    original=original, dual_positive=False)
    left = (target - constant) / d
    radius = (2 * EPS) / abs(d)
    interval = (left - radius, left + radius)
    clipped = (max(0., interval[0]), min(TOTAL, interval[1]))
    closed = clipped[0] <= clipped[1]
    positive = closed and clipped[1] > 0. and clipped[0] < TOTAL
    result = np.array([left, TOTAL-left])
    original_intersection_distance = min(left, TOTAL-left)
    unload = 1 if side == "L" else 0
    return dict(i=i, side=side, frame_id=s["key"], source_frame_id=study.ex[i]["frame_id"], physical_support=side,
        physical_unloading="LR"[unload], mode="双脚正载候选" if positive else "仅触及接触边界" if closed else "必要区间在物理域外",
        static_model=True, wheel_min_ground_gap_mm=1000*np.min(st["wheel_gaps"]), body_m_rad=study.raw[i]["pose"] if side=="L" else np.asarray(study.raw[i]["pose"])*old.m.BODY,
        world_origin="world X/Y and Z=ground; world wrench about frozen system CoM",
        axis_world_LR=axis, axes_error_from_plusX=axis_error, pivots_world_m_LR=piv, pivot_height_difference_m=height_error,
        D_m=d, gravity_difference_Nm=original["gravity_Roll_difference_Nm"], CoM_world_m=s["hw"]["CoM_world_m"],
        delta_tau_Nm=target, constant_Nm=constant, original_Fz_LR_N=s["desired"], exact_Fz_LR_N=result,
        exact_change_LR_N=result-s["desired"], original_unloading_N=s["desired"][unload], exact_unloading_N=result[unload],
        exact_distance_zero_N=left, exact_distance_W_N=TOTAL-left, exact_min_distance_N=original_intersection_distance,
        interval_L_N=interval, interval_R_N=[TOTAL-interval[1],TOTAL-interval[0]],
        closed_intersection_L_N=clipped if closed else None,
        positive_intersection_L_N=clipped if positive else None,
        intersection_endpoint_included=[clipped[0]>0.,clipped[1]<TOTAL] if positive else None,
        dual_positive=positive, exact_two_positive=bool(0.<left<TOTAL),
        exact_back_substitution_Nm=constant+d*left-target,
        original_gap_Nm=original["lower_bound_Linf_Roll_Nm"], original=original, original_grid_replay=playback)


def gate_one():
    study = signed_inputs()
    study.baseline()
    original = {(r["i"], r["side"]): r for r in read(PRIOR / "D_失败诊断与原始证书.json")
                if r["diagnosis"] == "原配载内点"}
    with np.load(PRIOR / "逐材料格有效面积坐标和三向反力.npz", allow_pickle=False) as data:
        prior = [analytic(study, i, side, original, data) for i in (1, 63) for side in "LR"]
    save("A_优先帧必要分载原始证据.json", prior)
    old.tab("A_逐侧优先帧必要分载与容差区间.csv",
            [{k: v for k, v in x.items() if k not in ("original", "original_grid_replay")} for x in prior])
    save("A_零次求解登记.json", dict(solver_calls=0, priorities=len(prior),
         positive_intersections=sum(row["dual_positive"] for row in prior), endpoints="共同E0及双侧064回放通过"))
    return study, original, prior


if __name__ == "__main__":
    old.OUT = OUT
    with old.n.free_roll_model():
        _, _, priorities = gate_one()
        for row in priorities:
            print(row["i"], row["side"], row["exact_unloading_N"], row["interval_L_N"],
                  row["dual_positive"], row["wheel_min_ground_gap_mm"])
