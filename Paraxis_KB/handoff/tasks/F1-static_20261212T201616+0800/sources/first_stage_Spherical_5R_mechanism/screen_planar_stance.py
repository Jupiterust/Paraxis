"""Screen the Paraxis planar linkage around an 800 mm standing pose."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from scipy.ndimage import label


ROOT = Path(__file__).resolve().parent
BASELINE = ROOT / "B基准与第二组接口" / "B_运动学与接口基准.json"
GROUND_HEIGHT_MM = 800.0
DEFAULT_FOOT_OFFSET_MM = 50.0
CLEARANCE_SCENARIO_MM = 5.0


def norm(v):
    return np.linalg.norm(v, axis=-1)


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def polar(radius, angle):
    return radius[..., None] * np.stack([np.sin(angle), -np.cos(angle)], axis=-1)


def designs(stand):
    # Keep dimensions close to the B interface in the search, and allow longer input links.
    axis_radii = np.array([90, 100, 110, 125, 150, 175, 200, 225, 250, 275, 300.0])
    standing_angles = np.arange(40.0, 71.0, 5)
    ratio = np.arange(10, 20) / 20
    l1, l2, g1, g2, t = np.meshgrid(axis_radii, axis_radii, -standing_angles, standing_angles,
                                    ratio, indexing="ij")
    l1, l2, g1, g2, t = (v.ravel() for v in (l1, l2, g1, g2, t))
    g1, g2 = np.deg2rad(g1), np.deg2rad(g2)
    c, d = polar(l1, g1), polar(l2, g2)
    p = c + t[:, None] * (stand - c)
    return {
        "l1": l1, "l2": l2, "l3": norm(p - c), "l4": norm(p - d), "l5": norm(stand - p),
        "g1": g1, "g2": g2, "ratio": t,
        "C_side": np.sign(cross(stand, c)), "D_side": np.sign(cross(p, d)),
        "P_side": np.sign(cross(d - c, p - c)),
    }


def intersect_from_origin(aim, radius, other_radius, side):
    """Point on |point|=radius and |point-aim|=other_radius, on the chosen side."""
    length = norm(aim)
    unit = aim / np.maximum(length[..., None], 1e-9)
    along = (radius**2 - other_radius**2 + length**2) / (2 * np.maximum(length, 1e-9))
    perpendicular_sq = radius**2 - along**2
    turn = np.stack([-unit[..., 1], unit[..., 0]], axis=-1)
    point = along[..., None] * unit + (side * np.sqrt(np.maximum(perpendicular_sq, 0)))[..., None] * turn
    return point, (perpendicular_sq > 1e-8) & (length > 1e-8)


def segment_radius(a, b):
    span = b - a
    t = np.clip(-np.sum(a * span, axis=-1) / np.maximum(np.sum(span**2, axis=-1), 1e-9), 0, 1)
    return norm(a + t[..., None] * span)


def inverse(family, targets, drive1, drive2, motor_radius, foot_offset):
    """Solve the same C, D and P assembly branches that contain the standing pose."""
    f = {name: v[:, None] for name, v in family.items()}
    e = np.broadcast_to(targets, (len(f["l1"]), *targets.shape))
    c, ok_c = intersect_from_origin(e, f["l1"], f["l3"] + f["l5"], f["C_side"])
    p = c + f["ratio"][..., None] * (e - c)
    d, ok_d = intersect_from_origin(p, f["l2"], f["l4"], f["D_side"])
    g1 = np.arctan2(c[..., 0], -c[..., 1])
    g2 = np.arctan2(d[..., 0], -d[..., 1])
    drive = np.rad2deg(np.stack([g1 - f["g1"], g2 - f["g2"]], axis=-1))
    reach = ((drive[..., 0] >= drive1[0] - 1e-9) & (drive[..., 0] <= drive1[1] + 1e-9)
             & (drive[..., 1] >= drive2[0] - 1e-9) & (drive[..., 1] <= drive2[1] + 1e-9))
    branch = f["P_side"] * cross(d - c, p - c) > 1e-8
    floor = e[..., 1] - foot_offset
    no_floor_contact = np.minimum(np.minimum(c[..., 1], d[..., 1]), p[..., 1]) >= floor - 1e-8
    clearance = np.minimum(segment_radius(c, e), segment_radius(d, p)) - motor_radius
    valid = ok_c & ok_d & reach & branch & no_floor_contact & (clearance >= 0)
    return {"valid": valid, "C": c, "D": d, "P": p, "E": e, "drive_deg": drive,
            "motor_centerline_clearance_mm": clearance}


def foot_jacobian(c, d, p, ratio):
    """Analytic Jacobian from the two output azimuths (rad) to foot position (mm)."""
    c_dot = np.stack([-c[..., 1], c[..., 0]], axis=-1)
    d_dot = np.stack([-d[..., 1], d[..., 0]], axis=-1)
    left, right = p - c, p - d
    matrix = np.stack([left, right], axis=-2)
    rhs = np.zeros_like(matrix)
    rhs[..., 0, 0] = np.sum(left * c_dot, axis=-1)
    rhs[..., 1, 1] = np.sum(right * d_dot, axis=-1)
    p_jac = np.linalg.solve(matrix, rhs)
    e_jac = p_jac / ratio[..., None, None]
    e_jac[..., :, 0] -= (1 / ratio - 1)[..., None] * c_dot
    return e_jac


def prefix_lengths(mask):
    """Length of the continuous valid prefix from the standing sample."""
    return np.cumprod(mask, axis=-1).sum(axis=-1) - 1


def motion_paths(step, stand):
    horizontal = np.arange(0, 400 + step / 2, step)
    squat = np.arange(0, 300 + step / 2, step)
    extend = np.arange(0, 300 + step / 2, step)
    def column(x, z):
        return np.column_stack(np.broadcast_arrays(x, z))
    return {
        "back": column(-horizontal, stand[1]),
        "forward": column(horizontal, stand[1]),
        "squat": column(0, stand[1] + squat),
        "extend": column(0, stand[1] - extend),
    }


def sample_paths(family, check, step, stand):
    lengths, details = {}, {}
    for name, targets in motion_paths(step, stand).items():
        details[name] = check(family, targets)
        lengths[name] = np.maximum(0, prefix_lengths(details[name]["valid"]) * step)
    return lengths, details


def pick(family, check, stand):
    pose = check(family, stand[None, :])
    indexes = np.flatnonzero(pose["valid"][:, 0])
    reduced = {name: values[indexes] for name, values in family.items()}
    jac = foot_jacobian(*(pose[key][indexes, 0] for key in ("C", "D", "P")), reduced["ratio"])
    singular = np.linalg.svd(jac, compute_uv=False)
    # Limit temporary array sizes while screening a larger dimensional range.
    paths = motion_paths(5.0, stand)
    travel = {name: np.zeros(len(indexes)) for name in ("back", "forward", "squat")}
    for lo in range(0, len(indexes), 1400):
        slab = slice(lo, lo + 1400)
        subset = {name: values[slab] for name, values in reduced.items()}
        for name in travel:
            travel[name][slab] = 5 * prefix_lengths(check(subset, paths[name])["valid"])
    both = np.minimum(travel["back"], travel["forward"])
    local = np.minimum(both, travel["squat"])
    transmission = singular[:, 0] / singular[:, 1]
    sizes = np.maximum(reduced["l1"], reduced["l2"])
    choices = []
    for name, cap in (("短输入杆", 110), ("较大下蹲余量", 175)):
        subset = np.flatnonzero(sizes <= cap)
        order = np.lexsort((transmission[subset], -both[subset], -local[subset]))
        choices.append((name, int(subset[order[0]])))
    return reduced, len(indexes), choices


def assess(family, check, stand):
    pose = check(family, stand[None, :])
    error = max(abs(float(norm(pose[b][0, 0] - pose[a][0, 0])) - family[name][0])
                for a, b, name in (("C", "P", "l3"), ("D", "P", "l4"), ("P", "E", "l5")))
    assert pose["valid"][0, 0] and error < 1e-7
    jac = foot_jacobian(*(pose[key][:, 0] for key in ("C", "D", "P")), family["ratio"])
    singular = np.linalg.svd(jac, compute_uv=False)[0]
    assert singular[1] > 0
    tracks, details = sample_paths(family, check, 0.25, stand)
    sigma_min, clearance_min = [], []
    for result in details.values():
        stop = prefix_lengths(result["valid"])[0] + 1
        points = (result[key][0, :stop] for key in ("C", "D", "P"))
        motion_jac = foot_jacobian(*points, np.broadcast_to(family["ratio"], (stop,)))
        sigma_min.append(np.linalg.svd(motion_jac, compute_uv=False)[:, 1].min())
        clearance_min.append(result["motor_centerline_clearance_mm"][0, :stop].min())
    c, d, p = (pose[key][0, 0] for key in ("C", "D", "P"))
    summary = {name: float(family[name][0]) for name in ("l1", "l2", "l3", "l4", "l5")}
    alignment = abs(np.dot(p - c, p - d) / (summary["l3"] * summary["l4"]))
    summary.update(standing_g1_deg=float(np.rad2deg(family["g1"][0])),
                   standing_g2_deg=float(np.rad2deg(family["g2"][0])),
                   standing_CD_horizontal_mm=d[0] - c[0],
                   standing_CP_DP_acute_deg=np.rad2deg(np.arccos(np.clip(alignment, 0, 1))),
                   standing_sigma_min_mm_per_rad=singular[1], standing_condition=singular[0]/singular[1],
                   standing_E_vertical_100N_group1_abs_torque_Nm=abs(jac[0, 1, 0]) * 0.1,
                   standing_E_vertical_100N_group2_abs_torque_Nm=abs(jac[0, 1, 1]) * 0.1,
                   path_sigma_min_mm_per_rad=min(sigma_min),
                   standing_motor_centerline_clearance_mm=pose["motor_centerline_clearance_mm"][0, 0],
                   path_motor_centerline_clearance_mm=min(clearance_min))
    summary.update({name + "_mm": track[0] for name, track in tracks.items()})
    return summary, (c, d, p, stand)


def plot_workspace(family, check, pose, motor_radius, output):
    c, d, p, e = pose
    x = np.arange(-400, 401, 4)
    z = np.unique(np.r_[np.arange(e[1] - 300, e[1] + 301, 4), e[1]])
    xv, zv = np.meshgrid(x, z)
    targets = np.column_stack([xv.ravel(), zv.ravel()])
    solved = check(family, targets)["valid"].reshape(xv.shape)
    groups, _ = label(solved)
    origin = groups[np.flatnonzero(z == e[1])[0], np.flatnonzero(x == e[0])[0]]
    assert origin > 0
    connected = groups == origin
    plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei"], "axes.unicode_minus": False})
    fig, ax = plt.subplots(figsize=(7.0, 8.4), dpi=175, layout="constrained")
    ax.scatter(xv[connected], zv[connected], s=4, c="#c5dfd1", marker="s", alpha=0.65, linewidth=0,
               label="站立分支相连的足端取样")
    ax.add_patch(Circle((0, 0), motor_radius, fc="#e9edf3", ec="#8091a8", ls="--", lw=1.0,
                        label="电机投影半径"))
    for start, end, color, style in (([0, 0], c, "#2e5cb7", "--"), ([0, 0], d, "#d66327", "--"),
                                      (c, e, "#087f76", "-"), (d, p, "#8c611c", "-")):
        ax.plot(*np.array([start, end]).T, lw=2.7, color=color, ls=style, solid_capstyle="round")
    for title, point in zip(("O", "C", "D", "P", "E"), ((0, 0), c, d, p, e)):
        ax.scatter(*point, color="#202d3b", s=18, zorder=4)
        ax.annotate(title, point, xytext=(5, 4), textcoords="offset points", fontsize=10)
    ax.axhline(-GROUND_HEIGHT_MM, color="#90a2b3", lw=0.9, ls=":", label="站立地面")
    ax.set(xlim=(-420, 420), ylim=(min(-GROUND_HEIGHT_MM, z[0]) - 20, 105),
           xlabel="平面内前后位置（mm）", ylabel="相对 O 的高度（mm）")
    ax.set_aspect("equal")
    ax.set_title(f"O 离地 {GROUND_HEIGHT_MM:g} mm · E 离地 {GROUND_HEIGHT_MM + e[1]:g} mm",
                 loc="left", pad=13)
    ax.grid(alpha=0.2)
    ax.legend(loc="lower left", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(output, facecolor="white")
    plt.close(fig)


def write_motion_reference(family, check, stand, baseline, output):
    """Export the two output directions and the matching B actuator angles."""
    q1_center, q5_center = (baseline["angles_and_phases"][key]
                            for key in ("q1_center", "q5_center"))
    start_angles = np.rad2deg([family["g1"][0], family["g2"][0]])
    foot_offset = GROUND_HEIGHT_MM + stand[1]
    rows = []
    for name, targets in motion_paths(1.0, stand).items():
        solution = check(family, targets)
        last = int(prefix_lengths(solution["valid"])[0])
        for k in range(last + 1):
            x, z = targets[k]
            delta1, delta2 = solution["drive_deg"][0, k]
            gamma1, gamma2 = start_angles + [delta1, delta2]
            rows.append(dict(path=name, distance_mm=k, E_x_mm=x, E_z_mm=z, O_to_floor_mm=foot_offset - z,
                             theta1_deg=90, theta2_deg=90, gamma1_deg=gamma1, gamma2_deg=gamma2,
                             delta_azimuth_1_deg=delta1, delta_azimuth_2_deg=delta2,
                             gamma2_minus_gamma1_deg=gamma2 - gamma1,
                             B_J1_CAD_deg=q1_center + delta1, B_J5_CAD_deg=q5_center + delta1))
    with output.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows({key: f"{value:.6f}" if isinstance(value, (float, np.floating)) else value
                          for key, value in row.items()} for row in rows)


def main(output, foot_offset):
    baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
    motor_radius = max(motor["radius_mm"] for motor in baseline["space"]["fixed_motor_cylinders"].values())
    drive1 = baseline["limits"]["delta_phi_normal_deg"]
    drive2 = [-20, 20]
    stand = np.array([0.0, foot_offset - GROUND_HEIGHT_MM])

    def check(family, targets):
        return inverse(family, targets, drive1, drive2, motor_radius, foot_offset)

    def check_with_margin(family, targets):
        return inverse(family, targets, drive1, drive2, motor_radius + CLEARANCE_SCENARIO_MM, foot_offset)

    family = designs(stand)
    valid, count, choices = pick(family, check_with_margin, stand)
    rows = []
    output.mkdir(parents=True, exist_ok=True)
    for name, index in choices:
        selected = {key: value[index:index + 1] for key, value in valid.items()}
        record, pose = assess(selected, check, stand)
        travel_with_margin, _ = sample_paths(selected, check_with_margin, 0.25, stand)
        record.update({key + "_with_5mm_centerline_margin_mm": value[0]
                       for key, value in travel_with_margin.items()})
        rows.append({"candidate": name, "O_to_floor_mm": GROUND_HEIGHT_MM, "E_to_floor_mm": foot_offset,
                     "standing_OE_mm": -stand[1], **record})
        if name == "短输入杆":
            plot_workspace(selected, check_with_margin, pose, motor_radius,
                           output / f"{GROUND_HEIGHT_MM:g}mm_站立与工作空间.png")
            write_motion_reference(selected, check_with_margin, stand, baseline,
                                   output / "第二组_平面行程基准.csv")
    with (output / f"{GROUND_HEIGHT_MM:g}mm_杆长候选.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows({k: f"{v:.6f}" if isinstance(v, (float, np.floating)) else v
                          for k, v in row.items()} for row in rows)
    print(f"{count} / {len(family['l1'])} can close at standing within the screen")
    for row in rows:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--foot-offset-mm", type=float, default=DEFAULT_FOOT_OFFSET_MM)
    args = parser.parse_args()
    if not 0 <= args.foot_offset_mm < GROUND_HEIGHT_MM:
        parser.error("E's height above ground must be at least zero and below O's height")
    root = ROOT / f"{GROUND_HEIGHT_MM:g}mm站立筛选"
    if args.foot_offset_mm > 0:
        root /= f"E离地{args.foot_offset_mm:g}mm"
    main(args.output or root, args.foot_offset_mm)
