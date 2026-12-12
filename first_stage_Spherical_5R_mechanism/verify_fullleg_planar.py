"""Cross-check the Paraxis CAD motion and calculate a planar load/velocity map."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from screen_planar_stance import cross, foot_jacobian, intersect_from_origin, norm, polar


ROOT = Path(__file__).resolve().parent / "800mm站立筛选" / "E离地50mm"
CAD = ROOT / "双球面5R_整腿仿真"
OUTPUT = ROOT / "整腿平面数值复核"
MOTION_DIRECTIONS = {"forward": (1, 0), "back": (-1, 0), "squat": (0, 1), "extend": (0, -1)}


def reference(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return next(row for row in csv.DictReader(stream) if row["candidate"] == "短输入杆")


def forward(gamma, links, branch):
    """Find P on the selected planar assembly branch and extend CP to E."""
    oc, od, cp, dp, pe = links
    c, d = polar(oc, gamma[..., 0]), polar(od, gamma[..., 1])
    cp_vector, valid = intersect_from_origin(d - c, cp, dp, branch)
    if not np.all(valid):
        raise ValueError("A selected planar pose has no regular P intersection")
    return c, d, c + cp_vector, c + (1 + pe / cp) * cp_vector


def export_audit(motion, gamma, jac, singular, rate, residual, path):
    columns = ("path", "s_mm", "O_to_floor_mm", "has_CAD_replay_transform", "gamma1_deg", "gamma2_deg",
               "planar_FK_error_mm", "sigma_min_mm_per_rad", "condition_number",
               "G1_torque_for_forward_100N_Nm", "G2_torque_for_forward_100N_Nm",
               "G1_torque_for_upward_100N_Nm", "G2_torque_for_upward_100N_Nm",
               "G1_rate_for_100mm_s_on_path_deg_s", "G2_rate_for_100mm_s_on_path_deg_s")
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        for i, row in enumerate(motion):
            data = [*np.rad2deg(gamma[i]), residual[i], singular[i, 1], singular[i, 0] / singular[i, 1],
                    *(jac[i].ravel() * 0.1), *rate[i]]
            writer.writerow([row["path"], row["s_mm"], row["floor_mm"], row["has_replay"],
                             *(f"{value:.11g}" for value in data)])


def main(cad, output):
    leg = reference(ROOT / "800mm_杆长候选.csv")
    links = np.array([float(leg[f"l{i}"]) for i in range(1, 6)])
    stand_gamma = np.array([float(leg["standing_g1_deg"]), float(leg["standing_g2_deg"])])
    with (cad / "整腿_连续姿态驱动.jsonl").open(encoding="utf-8-sig") as stream:
        replay = [json.loads(line) for line in stream if line.strip()]
    with (cad / "整腿_全行程间隙.csv").open(encoding="utf-8-sig", newline="") as stream:
        gap_rows = list(csv.DictReader(stream))
    assert all(row["theta_deg"] == [90, 90] for row in replay)
    assert not any(row["非配合候选干涉"].strip() for row in gap_rows)
    replay_index = {(row["path"], round(row["s_mm"], 6)): i for i, row in enumerate(replay)}
    motion_index = {}
    for row in gap_rows:
        path, step = row["路径"], round(float(row["行程_mm"]), 6)
        key = (path, step)
        phase = [float(row[f"第{i}组Δγ_deg"]) for i in ("一", "二")]
        point = dict(path=path, s_mm=step, floor_mm=float(row["O离地_mm"]), delta_gamma_deg=phase,
                     has_replay=key in replay_index)
        if key in motion_index:
            old = motion_index[key]
            assert abs(old["floor_mm"] - point["floor_mm"]) < 1e-9
            assert np.allclose(old["delta_gamma_deg"], phase, atol=1e-9, rtol=0)
        else:
            motion_index[key] = point
    assert replay_index.keys() <= motion_index.keys() and len(replay_index) == len(replay)
    motion = list(motion_index.values())
    gamma = np.deg2rad(np.array([row["delta_gamma_deg"] for row in motion]) + stand_gamma)
    points = {name: np.array([row["C_D_P_E_mm"][name] for row in replay]) for name in "CDPE"}
    standing = next(i for i, row in enumerate(motion) if row["s_mm"] == 0)
    replay_standing = next(i for i, row in enumerate(replay) if row["s_mm"] == 0)
    down = points["E"][replay_standing] / norm(points["E"][replay_standing])
    assert abs(down[0]) < 1e-9
    plane = np.column_stack((np.cross([1, 0, 0], down), -down))
    cad_c, cad_d, cad_p, cad_e = (points[name] @ plane for name in "CDPE")
    branch = np.sign(cross(cad_d[replay_standing] - cad_c[replay_standing],
                           cad_p[replay_standing] - cad_c[replay_standing]))
    c, d, p, e = forward(gamma, links, branch)
    expected_e = np.array([[MOTION_DIRECTIONS[row["path"]][0] * row["s_mm"],
                            50.0 - row["floor_mm"]] for row in motion])
    residual = norm(e - expected_e)
    assert residual.max() < 1e-5
    matched = np.array([replay_index.get(key, -1) for key in motion_index])
    present = matched >= 0
    replay_error = max(norm(model[present] - measured[matched[present]]).max()
                       for model, measured in zip((c, d, p, e), (cad_c, cad_d, cad_p, cad_e)))
    assert replay_error < 1e-5
    recorded_phases = np.array([row["delta_gamma_deg"] for row in replay])[matched[present]]
    gamma_error = abs(np.rad2deg(gamma[present]) - stand_gamma - recorded_phases).max()
    assert gamma_error < 1e-8
    ratio = np.full(len(motion), links[2] / (links[2] + links[4]))
    jac = foot_jacobian(c, d, p, ratio)
    eps = 1e-6
    finite_difference = np.stack([(forward(gamma + h, links, branch)[-1] -
                                   forward(gamma - h, links, branch)[-1]) / (2 * eps)
                                  for h in eps * np.eye(2)], axis=-1)
    jac_error = abs(jac - finite_difference).max()
    assert jac_error < 1e-5
    singular = np.linalg.svd(jac, compute_uv=False)
    with_rate = np.array([MOTION_DIRECTIONS[row["path"]] for row in motion], dtype=float) * 100
    rate = np.rad2deg(np.linalg.solve(jac, with_rate[..., None])[..., 0])
    output.mkdir(exist_ok=True, parents=True)
    export_audit(motion, gamma, jac, singular, rate, residual, output / "整腿_平面雅可比与单位载荷.csv")
    print(f"gap rows={len(gap_rows)}, path/distance keys={len(motion)}, replay={len(replay)}")
    print(f"Errors: refined target FK={residual.max():g} mm, CAD replay={replay_error:g} mm, "
          f"gamma={gamma_error:g} deg, analytic vs. finite-difference Jacobian={jac_error:g} mm/rad")
    print(f"Standing J [mm/rad]: {jac[standing].tolist()}")
    print(f"Min singular value: {singular[:, 1].min():.6f}, max condition: "
          f"{(singular[:, 0]/singular[:, 1]).max():.6f}")
    metrics = {"Forward 100N": jac[:, 0, :] * 0.1, "Upward 100N": jac[:, 1, :] * 0.1,
               "Foot 100mm/s on each path": rate}
    for name, values in metrics.items():
        extremes = np.abs(values).argmax(axis=0)
        print(name, [(float(values[k, j]), motion[k]["path"], motion[k]["s_mm"])
                     for j, k in enumerate(extremes)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cad", type=Path, default=CAD)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    main(args.cad, args.output)
