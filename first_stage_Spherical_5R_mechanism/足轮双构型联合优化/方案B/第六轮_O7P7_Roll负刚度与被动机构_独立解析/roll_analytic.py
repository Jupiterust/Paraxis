"""Signed Roll study. Read frozen evidence and evaluate closed-form expressions only."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
TASKS = ROOT / "第六轮_任务书待联合审核"
STEM = "Paraxis_O7P7_Roll负刚度力律与被动机构可实现性_独立解析研究"
TASK = TASKS / (STEM + "正式执行任务书_v1.0_待三方签批.md")
SIGN = TASKS / (STEM + "_v1.0_三方签批记录.md")
TASK_SHA = "fcfef419a9b4ef3d55b258b0f6ba0c9e51e26f75121a4eae803707a49d90a1c6"
GATE = ROOT / "第六轮_O7P7水平A板_真实足踝与执行器适配_第一关"
EXACT = ROOT / "第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"
HAND = ROOT / "第六轮_O7P7-AA2工程裕量与实体交接"
CERT = ROOT / "第六轮_O7P7左母起步首分段_全约束区间验证_CD补证"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def emit_csv(name, values):
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=values[0].keys())
        writer.writeheader()
        writer.writerows(values)


def emit_json(name, value):
    (OUT / name).write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def pin():
    assert TASK.stat().st_size == 7919 and sha(TASK) == TASK_SHA
    assert TASK_SHA.upper() in SIGN.read_text(encoding="utf-8-sig")
    refs = [TASK.parent / item for item in re.findall(r"\[[^\]]+\]\(([^)]+)\)", TASK.read_text(encoding="utf-8-sig"))]
    assert len(refs) == 5 and all(p.is_file() for p in refs)
    first_manifest = read_json(GATE / "专项交付_SHA256.json")
    for file in ("01_130节点260物理足侧同帧需求.csv", "01_450mm水平四轮孤立证据.csv",
                 "01_优先与边界工况.csv", "第一关验收总账.json"):
        assert sha(GATE / file) == first_manifest[file]
    frozen = read_json(GATE / "签批与归档指纹.json")["inputs"]
    for i in (EXACT / "冻结参数与实际材料映射.json", EXACT / "strict_model.py", EXACT / "endpoint.py",
              HAND / "实体_路径变换同帧扳手和轮式定姿.json", CERT / "补证验收与双账.json"):
        assert sha(i) == frozen[str(i)]
    return [TASK, SIGN, *refs, GATE / "专项交付_SHA256.json", GATE / "签批与归档指纹.json",
            GATE / "第一关验收总账.json", GATE / "01_优先与边界工况.csv", EXACT / "冻结参数与实际材料映射.json",
            HAND / "实体_路径变换同帧扳手和轮式定姿.json", CERT / "补证验收与双账.json"]


def paired_row(src, b, k, zero):
    side = src["physical_leg"]
    sigma = 1 if side == "L" else -1
    r = math.radians(float(src["local_Roll_axis_deg"]))
    q = float(src["mirror_Roll_rad"])
    need = float(src["mirror_Roll_demand_Nm"])
    foot = float(src["physical_Roll_net_Nm"])
    fitted = b - k * q
    assert abs(sigma * r - q) < 2e-16
    assert abs(sigma * foot - need) < 1e-12
    return dict(frame=src["frame_id"], direction=src["direction"], node=int(src["node"]), physical_side=side,
                contact=src["role"], source_version=src["version"], force_key=src["force_key"],
                Fz_N=float(src["normal_Fz_N"]), physical_r_rad=r, mirror_q_rad=q, T_S_observed_Nm=foot,
                T_I_observed_Nm=-foot, sigma_T_S_required_Nm=need, sigma_T_S_law_Nm=fitted,
                Q_R_required_Nm=-need, Q_R_law_Nm=-fitted, Q_R_law_minus_required_Nm=need-fitted,
                U_minus_Uqstar_J=-.5*k*(q-zero)**2)


def wheel_rows(b,k,zero):
    for src in rows(GATE / "01_450mm水平四轮孤立证据.csv"):
        r = math.radians(json.loads(src["physical_RPY_deg"])[0])
        side = src["physical_leg"]
        sigma = 1 if side == "L" else -1
        q = sigma*r
        foot = float(json.loads(src["shaft_gravity_hold_RPY_Nm"])[0])
        fit = b-k*q
        yield dict(frame=src["frame_id"], direction="wheel", node=0, physical_side=side,
                   contact="四轮地面接触、两足悬空的孤立定姿", source_version="水平A板孤立端点，slot_mass静力归档",
                   force_key="slot_mass", Fz_N=0., physical_r_rad=r, mirror_q_rad=q, T_S_observed_Nm=foot,
                   T_I_observed_Nm=-foot, sigma_T_S_required_Nm=sigma*foot, sigma_T_S_law_Nm=fit,
                   Q_R_required_Nm=-sigma*foot, Q_R_law_Nm=-fit, Q_R_law_minus_required_Nm=sigma*foot-fit,
                   U_minus_Uqstar_J=-.5*k*(q-zero)**2)


def work_by_path(main):
    output = []
    for direct in ("L","R"):
        for side in ("L","R"):
            group = sorted((r for r in main if r["direction"] == direct and r["physical_side"] == side),
                           key=lambda r: r["node"])
            assert [r["node"] for r in group] == list(range(65))
            q = [r["mirror_q_rad"] for r in group]
            U = [r["U_minus_Uqstar_J"] for r in group]
            increments = [a-b for a,b in zip(U,U[1:])]
            output.append(dict(direction=direct, physical_side=side, nodes=len(group),
                               q_first_rad=q[0], q_last_rad=q[-1], q_min_rad=min(q), q_max_rad=max(q),
                               U_first_J=U[0], U_last_J=U[-1], W_forward_J=U[0]-U[-1],
                               W_reverse_J=U[-1]-U[0], forward_released_J=sum(max(0,t) for t in increments),
                               forward_absorbed_J=sum(max(0,-t) for t in increments)))
    return output


def main():
    source = pin()
    params = read_json(EXACT / "冻结参数与实际材料映射.json")
    b, k = params["bp"], params["kp"]
    zero = b/k
    main_csv = rows(GATE / "01_130节点260物理足侧同帧需求.csv")
    assert len(main_csv) == len({(r["direction"],r["node"],r["physical_leg"]) for r in main_csv}) == 260
    main = [paired_row(r,b,k,zero) for r in main_csv]
    side_check = [paired_row(r,b,k,zero) for r in rows(GATE / "01_优先与边界工况.csv")
                  if r["version"] == "063固定分载最大CoP_CI"]
    onset = sorted((r for r in main if r["node"] in (0,63,64)),
                   key=lambda r: (r["node"],r["direction"],r["physical_side"]))
    w = list(wheel_rows(b,k,zero))
    assert len(onset)==12 and len(side_check)==4 and len(w)==2
    emit_csv("01_作用端与同帧能量.csv", onset+side_check+w)
    work = work_by_path(main)
    emit_csv("02_逐足归档路径能量.csv", work)
    lo = min(r["mirror_q_rad"] for r in main)
    hi = max(r["mirror_q_rad"] for r in main)
    u = lambda a: -.5*k*(a-zero)**2
    a = -b
    q_a = lambda q: a*math.cos(q)+k*math.sin(q)
    qa_dead = -math.atan2(a,k)
    delta = u(lo)-u(hi)
    assert abs(delta-.566438625)<1e-9 and abs(lo-zero)<2e-16
    assert max(abs(r["Q_R_law_minus_required_Nm"]) for r in main) <= 1e-7
    h = params["offset_m"]
    sole = [m for m in params["spec"]["parts"] if m["host"] == "sole"]
    z_m = params["sole_mass_kg"]*(params["foot_cg"][2]-h)
    z_m += sum(m["kg"]*(m["offset_mm"][2]/1000-h) for m in sole)
    assert all(m["offset_mm"][1] == params["foot_cg"][1] == 0 for m in sole)
    grav_k = -9.81*z_m
    # Numerical identity checks in normalized units. No geometry dimensions chosen.
    # k_L = k on a unit normalization; x0² is set in relative energy units.
    n = hi - zero
    x0 = math.sqrt(2)*n
    max_err = 0.
    for i in range(101):
        t = n*i/100
        x = math.sqrt(x0*x0-t*t)
        dx = -t/x
        d2x = -(x0*x0)/x**3
        assert x>0
        max_err=max(max_err,abs(-k*x*dx-k*t),abs(k*(dx*dx+x*d2x)+k))
    assert max_err < 1e-13
    ledger=read_json(CERT / "补证验收与双账.json")
    assert ledger["cumulative_optimization"] == 11931
    emit_json("03_解析量与能量账.json", {
        "b_Nm":b, "k_Nm_per_rad":k, "q_star_rad":zero, "q_l_rad":lo,"q_u_rad":hi,
        "free_gravity_tangent_stiffness_Nm_per_rad":grav_k,
        "conditional_free_064_total_curvature_Nm_per_rad":grav_k-k,
        "endpoint_release_J":delta, "endpoint_reverse_absorption_J":delta,
        "q_star_to_zero_release_J":u(zero)-u(0.), "zero_to_high_release_J":u(0.)-u(hi),
        "forward_work_dual_at_nodes_J":[work[0]["W_forward_J"]+work[1]["W_forward_J"],
                                       work[2]["W_forward_J"]+work[3]["W_forward_J"]],
        "max_archive_roll_residual_260_Nm":max(abs(r["Q_R_law_minus_required_Nm"]) for r in main),
        "route_A_zero_rest_normalized_curve": {
            "Q_lo_Nm":q_a(lo), "Q_hi_Nm":q_a(hi), "dead_point_rad":qa_dead,
            "dead_point_deg":math.degrees(qa_dead), "Q_error_upper_Nm":a*hi**2/2+k*hi**3/6,
            "U_curvature_upper_Nm_per_rad":-(k*math.cos(hi)-a*math.sin(hi))
        },
        "route_B_law_crosscheck_max_abs_float":max_err,
        "route_B_energy_times_two_J":2*delta,
        "wheel_max_roll_balance_deficit_Nm":max(abs(r["Q_R_law_minus_required_Nm"]) for r in w),
        "new_solve_calls":0, "new_entity_designs":0, "cumulative_solve_calls":11931,
        "frozen_interval_certificates":1, "robot_promotions":0, "formal_route_recommendations":0,
        "source_sha256":{str(p.resolve()):sha(p) for p in source}
    })
    print(f"Read-only checks pass. {len(main)} frozen rows, {len(onset+side_check+w)} detailed rows, endpoint {delta:.12f} J.")


if __name__ == "__main__":
    main()

