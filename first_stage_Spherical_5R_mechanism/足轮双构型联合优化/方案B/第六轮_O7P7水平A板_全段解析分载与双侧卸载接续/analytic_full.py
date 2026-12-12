"""Signed package A: frozen-pose reconstruction, arithmetic and archive replay only."""
from collections import Counter
from decimal import Decimal, localcontext
from pathlib import Path
import csv
import pprint
import sys

import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
PRIOR = ROOT / "第六轮_O7P7水平A板_双足法向分载反求"
sys.path.insert(0, str(PRIOR))
import normal_split as prior

old = prior.old
W, EPS = old.TOTAL, old.EQ
SEAL = "b42388a7220853197f69aba6cd20e65390252ebca0a8a06e1cd886d0f5f872e8"
SIGN_SEAL = "678f28c72ba86d5bd86c5b594af115f8f4ce510c66162d06b9ca93ab46b20ce8"
STEM = "Paraxis_O7P7水平A板全段解析分载与双侧卸载接续"
TASK = prior.TASKS / (STEM + "_正式执行任务书_v1.0_待三方签批.md")
SIGN = prior.TASKS / (STEM + "_v1.0_三方签批记录.md")
START = 11747
LIMITS = {"A": 0, "B": 116, "C": 8, "D": 36}
ARCHIVED = (0, 1, 16, 32, 48, 63, 64)
ROUND_N = 5e-12  # Only to flag indeterminate comparisons, never to widen an interval.
read, sha = prior.read, prior.sha


def save(name, value):
    old.save(name, value)


def table(name, records):
    data = old.norm(records)
    keys = list(dict.fromkeys(k for row in data for k in row))
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=keys)
        writer.writeheader()
        for record in data:
            writer.writerow({k: old.json.dumps(v, ensure_ascii=False) if isinstance(v, (list, dict)) else v
                             for k, v in record.items()})


def initialize():
    assert sha(TASK) == SEAL and sha(SIGN) == SIGN_SEAL
    assert SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert "11,747" in SIGN.read_text(encoding="utf-8-sig")
    assert not old.journal() and not old.journal("返回.jsonl")
    pins = {str(path): sha(path) for path in (TASK, SIGN, Path(__file__), PRIOR / "三方联合结项归档记录.md")}
    assert read(PRIOR / "专项验收与总账.json")["cumulative"] == START
    manifests = {PRIOR / "专项交付_SHA256.json",
                 prior.PRIOR / "专项交付_SHA256.json"}
    deps = read(PRIOR / "输入与签批指纹.json")["dependencies"]
    for file, expected in deps.items():
        assert sha(Path(file)) == expected, file
        pins[file] = expected
        if file.endswith("_SHA256.json"):
            manifests.add(Path(file))
    for manifest in sorted(manifests):
        pins[str(manifest)] = sha(manifest)
        for name, expected in read(manifest).items():
            path = manifest.parent / name
            assert sha(path) == expected, name
            pins[str(path)] = expected
    save("A_冻结输入与版本指纹.json", dict(started=prior.now(), task_sha256=SEAL, sign_sha256=SIGN_SEAL,
         files=pins, python=sys.version, numpy=np.__version__, scipy=old.scipy.__version__,
         prior_calls=START, budget=LIMITS, W_N=W, roll_eps_Nm=EPS, b_Nm=old.BP, k_Nm_per_rad=old.KP,
         comparison_resolution_N=ROUND_N, mirrored_world_plane="Y=0"))
    raw = read(old.PATH)["proof"]["rows"][:65]
    info = read(old.EX)["paths"]["L"]["selected"][:65]
    assert len(raw) == len(info) == 65
    return old.Study(raw, info)


def replay_record(study, archive, row, data):
    i, side, key = row["i"], row["side"], row["pressure_vector_key"]
    s = study.frame(i, side)
    assert not s["stop"] and row["frame_id"] == s["key"]
    ids = data[key + "_grid_global_0based"]
    points = data[key + "_points_world_m"]
    f = data[key + "_force_world_N"]
    assert np.array_equal(ids, s["ids"])
    assert np.max(abs(points - [p[3] for p in s["mat"]["points"]])) < 1e-8
    force = np.stack([f[ids // old.N == j].sum(axis=0) for j in range(2)])
    assert np.max(abs(force - np.asarray(row["checked_world_force_N"]))) < 1e-8
    mat = s["mat"]
    assert np.array_equal(mat["eq"][-1], mat["force"][0, 0, 2])
    replica = dict(s, mat=dict(mat, b=np.r_[mat["b"][:-1], force[0,2]]), desired=force[:,2])
    check = study.stats(replica, np.r_[f.ravel(), np.max(abs(np.asarray(row["leg_net_Nm"])))])
    for field in ("Pitch_Nm", "leg_net_Nm", "yaw_reaction_CPE_Nm", "E_force_on_CPE_N", "E_moment_on_CPE_Nm"):
        assert np.max(abs(np.asarray(check[field]) - np.asarray(row[field]))) < 1e-8, (key, field)
    assert check["Roll_max_error_Nm"] <= EPS and check["leg_margin_Nm"] >= -EPS
    assert check["active_reserve_deg"] >= -EPS and check["theta_margin_deg"] >= -EPS
    if i == 0:
        assert np.max(abs(force[:,2] - [73.575, 73.575])) < 1e-8
    elif i == 64:
        k = int(side == "R")
        assert abs(force[k,2]-W) < 1e-8 and np.max(np.abs(f[ids//old.N == 1-k])) < 1e-8
        assert check["CoP_edges_mm"][1-k] is None
    else:
        prior_inversion = archive[i,side]["exact_Fz_LR_N"]
        assert np.all(force[:,2] > 0) and max(abs(force[:,2]-prior_inversion)) < 1e-8
    return dict(i=i, side=side, frame_id=s["key"], pressure_vector_key=key,
                **{k: v for k, v in check.items() if k not in ("contact_world_m","world_contact_force_N","contact_global_id")})


def replay(study, archive):
    base = read(PRIOR/"A_共同E0与双侧064独立回放.json")
    solved = read(PRIOR/"完整配载与独立验收.json")
    records = [base["L0"], base["R0"], *base["endpoints"]]
    records += [q[k] for q in solved for k in ("primary","independent") if q[k]]
    assert len(records)==18 and len({(r["i"],r["side"]) for r in records})==14
    with np.load(PRIOR/"逐材料格坐标有效面积及三向力.npz", allow_pickle=False) as data:
        for suffix in ("_force_world_N","_points_world_m","_grid_global_0based"):
            assert np.array_equal(data["000_L_A_replay"+suffix],data["000_R_A_replay"+suffix])
        output = [replay_record(study, archive, r, data) for r in records]
    save("A_既有配载见证只读回放.json", output)
    return output


def inversion(study, i, side, archive):
    s = study.frame(i, side)
    if s["stop"]:
        raise ValueError(s["stop"])
    st = s["st"]
    pa = study.analytic(s)
    points = st["base"][:,0]
    axes = st["axes"][:,0]
    d = float(points[0,1] - points[1,1])
    assert abs(d) > 1e-12, "Roll 轴点横向间距退化"
    cm = np.asarray(s["hw"]["CoM_world_m"])
    g = pa["gravity_Roll_difference_Nm"]
    delta = pa["elastic_mirror_L_minus_R_Nm"]
    c = g+W*(points[1,1]-cm[1])
    left = (delta-c)/d
    radius = 2*EPS/abs(d)
    with localcontext() as ctx:
        ctx.prec = 45
        y_l,y_r,y_c,g_d,d_tau,w_d = map(lambda f: Decimal.from_float(float(f)),
                                         (points[0,1],points[1,1],cm[1],g,delta,W))
        independent = float((d_tau-g_d-w_d*(y_r-y_c))/(y_l-y_r))
    assert abs(left-independent) < ROUND_N
    unload_index = 1 if side=="L" else 0
    exact = W-left if unload_index else left
    original = s["desired"][unload_index]
    lo,hi = exact-radius,exact+radius
    is_endpoint = i in (0,64)
    endpoint = 73.575 if i==0 else 0.
    if is_endpoint:
        physical = (endpoint,endpoint,True,True) if lo<=endpoint<=hi else None
    else:
        low,high=max(lo,0.),min(hi,W)
        physical = (low,high,low>0.,high<W) if low<high or (low==high and 0.<low<W) else None
    prior_row=archive.get((i,side))
    if prior_row is not None:
        assert max(abs(np.array([left,W-left])-prior_row["exact_Fz_LR_N"])) < 1e-9
        assert abs(prior_row["D_m"]-d)<1e-12
    torque_residual = c+d*left-delta
    binding_error = c+d*((W-endpoint) if unload_index else endpoint)-delta if is_endpoint else None
    assert abs(torque_residual) < 1e-10
    return dict(i=i,side=side,source_path=study.ex[i]["path_id"],source_frame_id=study.ex[i]["frame_id"],
        frame_id=s["key"],physical_support=side if i else "双足",physical_unloading="LR"[unload_index],
        world_origin="归档世界坐标，地面 Z=0，整机合矩关于该帧质心", body_m_rad=st["st"].get("body",study.raw[i]["pose"] if side=="L" else np.asarray(study.raw[i]["pose"])*old.m.BODY),
        Roll_pivot_world_m_LR=points,Roll_axis_world_LR=axes,
        Roll_axis_from_world_plusX_max_error=np.max(abs(axes-[1.,0.,0.])),Roll_axis_height_difference_m=points[0,2]-points[1,2],
        shared_Roll_local_angle_rad=s["spring_q_rad"],shared_Roll_elastic_Nm=s["spring_Roll_Nm"],CoM_world_m=cm,
        closure_mm=1000*st["closure_m"],wheel_ground_gaps_mm=1000*st["wheel_gaps"],
        active_angles_order="L_M1,L_M2,L_M3,L_M4,R_M1,R_M2,R_M3,R_M4",active_angles_deg=st["motor_deg"],theta_deg=st["theta_deg"],
        strict_mirror_mapping_error=s.get("independent_geometry_mirror_errors"),
        grid_material_id_order="左足 0～719，右足 720～1439，按 x-major 和局部 y 编排",
        D_m=d,G_Nm=g,delta_tau_Nm=delta,constant_Nm=c,world_X_identity_coeff_error=pa["identity_max_coeff_error"],
        equation_back_error_Nm=torque_residual,independent_decimal_minus_float_left_N=independent-left,
        endpoint_fixed_split_difference_residual_Nm=binding_error,original_Fz_LR_N=s["desired"],
        exact_Fz_LR_N=[left,W-left],left_necessary_interval_N=[left-radius,left+radius],
        exact_unloading_N=exact,unloading_for_sequence_N=endpoint if is_endpoint else exact,
        original_unloading_N=original,unclipped_unloading_interval_N=[lo,hi],
        physical_unloading_interval_N=physical,early_exact_zero=not is_endpoint and exact==0.,
        load_proof="原格力回放通过" if i in ARCHIVED else "A 包解析必要条件")


def propagate(rows):
    """Forward reachable order intervals, followed by one backtracked sequence."""
    previous, failure = None, None
    for j,row in enumerate(rows):
        row["delta_unloading_exact_N"] = (row["unloading_for_sequence_N"]-rows[j-1]["unloading_for_sequence_N"]
                                          if j else None)
        box=row["physical_unloading_interval_N"]
        row["previous_reachable_unloading_interval_N"]=previous
        if failure is not None:
            row["reachable_unloading_interval_N"]=None
            continue
        if box is None:
            lo,hi=row["unclipped_unloading_interval_N"]
            delta=max(0.,-hi,lo-W)
            failure=dict(i=row["i"],reason="物理载荷域无交集",deficit_N=delta,
                         previous_reachable_interval_N=previous,interval_N=box,
                         raw_interval_N=[lo,hi],numerically_unresolved=bool(0.<delta<=ROUND_N))
            row["reachable_unloading_interval_N"]=None
            continue
        lo,hi,lc,hc=box
        if previous is not None and previous[1]<=hi:
            hc=previous[3] and (hc if previous[1]==hi else True)
            hi=previous[1]
        if lo>hi or (lo==hi and not (lc and hc)):
            gap=lo-hi
            failure=dict(i=row["i"],reason="无可达的非增分载",deficit_N=gap,
                         previous_reachable_interval_N=previous,interval_N=box,
                         numerically_unresolved=bool(0.<gap<=ROUND_N))
            row["reachable_unloading_interval_N"]=None
            continue
        previous=(lo,hi,lc,hc)
        row["reachable_unloading_interval_N"]=previous
    prefix=[r for r in rows if r["reachable_unloading_interval_N"] is not None]
    next_load=None
    for row in reversed(prefix):
        lo,hi,lc,hc=row["reachable_unloading_interval_N"]
        if next_load is not None and next_load>lo:
            lo,lc=next_load,True
        assert lo<hi or (lo==hi and lc and hc)
        target=row["unloading_for_sequence_N"]
        inside=lambda x: (lo<x or (x==lo and lc)) and (x<hi or (x==hi and hc))
        value=target if inside(target) else (hi if hc else (lo+hi)/2)
        assert inside(value)
        row["nonincreasing_witness_unloading_N"]=value
        next_load=value
    increments=np.diff([r["nonincreasing_witness_unloading_N"] for r in prefix])
    assert np.all(increments<=0.)
    status=("数值未决" if failure["numerically_unresolved"] else "阻断") if failure else (
        "严格下降" if np.all(increments<0.) else "非增，含平台")
    return dict(status=status,failed=failure,prefix_end=prefix[-1]["i"] if prefix else None,
        prefix_count=len(prefix), max_upward_exact_step_N=max((r["delta_unloading_exact_N"] for r in rows[1:]),default=None),
        exact_rises=[dict(i=r["i"],rise_N=r["delta_unloading_exact_N"]) for r in rows[1:] if r["delta_unloading_exact_N"]>0.],
        smallest_witness_decrease_N=float(-max(increments)) if len(increments) else None)


def main():
    study=initialize()
    archive={(r["i"],r["side"]):r for r in read(PRIOR/"归档原分载回放与必要区间.json")}
    replays=replay(study,archive)
    sides={}
    rows=[]
    geometry_block=None
    for i in range(65):
        for side in "LR":
            try:
                rows.append(inversion(study,i,side,archive))
            except (ValueError, AssertionError) as exc:
                geometry_block=dict(i=i,side=side,message=str(exc),frame_id=study.ex[i]["frame_id"])
                break
        if geometry_block:
            break
    for side in "LR":
        ordered=[r for r in rows if r["side"]==side]
        if ordered:
            sides[side]=propagate(ordered)
    passing=not geometry_block and len(rows)==130 and all(x["failed"] is None for x in sides.values())
    for row in rows:
        if row["i"] < 65:
            row["B_static_status"]="原格力回放通过" if row["i"] in ARCHIVED else "未求解"
    save("A_逐侧全段解析与顺序原始证据.json",rows)
    table("A_双侧逐帧解析分载及顺序表.csv",rows)
    save("A_解析关口与调用总账.json",dict(prior=START,cumulative=START,calls={k:0 for k in LIMITS},
        budget=LIMITS,geometry_block=geometry_block,directions=sides,indexed_frames=len(rows),
        archive_witnesses_replayed=len(replays),gate_pass=passing,robot_promoted=0,stop="A 包提交",
        remaining_eligible_if_continued=passing,proven_continuous_intervals=0))
    assert not old.journal() and not old.journal("返回.jsonl")
    pprint.pp(sides, width=130)
    print("Geometry block:",geometry_block,"rows:",len(rows),"gate_pass:",passing)


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
