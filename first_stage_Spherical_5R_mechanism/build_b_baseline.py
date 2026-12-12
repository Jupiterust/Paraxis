"""Verify the frozen B kinematic baseline and map space around the outer motors."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from screen_four_angles import DEFAULT_CONSTRAINTS, kinematics, load_mesh_vertices


def rotation_x(angles_deg):
    c, s = np.cos(np.deg2rad(angles_deg)), np.sin(np.deg2rad(angles_deg))
    z, o = np.zeros_like(c), np.ones_like(c)
    return np.stack([o, z, z, z, c, -s, z, s, c], axis=-1).reshape(-1, 3, 3)


def axis_frame(outer, center):
    outer = outer / np.linalg.norm(outer, axis=-1, keepdims=True)
    tangent = center - np.sum(outer * center, axis=-1, keepdims=True) * outer
    tangent /= np.linalg.norm(tangent, axis=-1, keepdims=True)
    return np.stack([outer, tangent, np.cross(outer, tangent)], axis=-1)


def component_rotations(data, axes, azimuth, w):
    joint_data = data["joints"]
    native_j3 = np.asarray(joint_data["J3"]["u_outward"])
    rotations = {}
    for i, (joint, flange, link) in enumerate((("J2", "L1", "L2"), ("J4", "L4", "L3"))):
        native_outer = np.asarray(joint_data[joint]["u_outward"])
        source_azimuth = data["angles"]["phases"][joint]["current_azimuth_plus_Y"]
        rotations[flange] = rotation_x(azimuth[i] - source_azimuth)
        rotations[link] = axis_frame(axes[i], -w) @ axis_frame(native_outer, native_j3).T
        prefix_map = {"J2_": "L1", "J4_": "L4", "J3_": "L2"}
        for role in data["assembly"]:
            if role[:3] in prefix_map and prefix_map[role[:3]] in rotations:
                rotations[role] = rotations[prefix_map[role[:3]]]
    return rotations


def check_cad_path(path, alpha, beta, zero):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    theta = np.array([float(row["CAD_θ_deg"]) for row in rows])
    phi = np.array([float(row["CAD_ϕ_deg"]) for row in rows])
    _, azimuth, _ = kinematics(alpha, beta, theta, phi)
    calculated = (azimuth - zero[:, None] + 180) % 360 - 180
    measured = np.array([[float(row[key]) for row in rows] for key in ("CAD_q1_deg", "CAD_q5_deg")])
    errors = np.abs(calculated - measured).max(axis=1)
    assert len(rows) == 41 and errors.max() < 1e-5
    return {"sample_count": len(rows), "max_abs_error_deg": errors.tolist(),
            "CAD_rows": rows}


def space_sweep(data, vertices, theta, phi, alpha, beta):
    axes, azimuth, _ = kinematics(alpha, beta, theta, phi)
    t, p = np.deg2rad(theta), np.deg2rad(phi)
    w = np.column_stack([np.cos(t), np.sin(t) * np.cos(p), np.sin(t) * np.sin(p)])
    rotations = component_rotations(data, axes, azimuth, w)
    section_points = []
    axial_min, axial_max = np.full(len(theta), np.inf), np.full(len(theta), -np.inf)
    extremal_roles = np.empty((2, len(theta)), dtype=object)
    mid = int(np.argmin(np.abs(theta - 90)))
    for role, points in vertices.items():
        points = np.unique(np.round(points, decimals=8), axis=0)
        rotation = rotations[role]
        # A planar triangle cannot extend farther axially than its vertices.
        x = rotation[:, 0, :] @ points.T
        part_min, part_max = x.min(axis=1), x.max(axis=1)
        extremal_roles[0, part_min < axial_min] = role
        extremal_roles[1, part_max > axial_max] = role
        axial_min, axial_max = np.minimum(axial_min, part_min), np.maximum(axial_max, part_max)
        poses = rotation[::20]
        plot_points = np.einsum("tij,pj->tpi", poses, points).reshape(-1, 3)
        section_points.append((plot_points[:, 0], np.linalg.norm(plot_points[:, 1:], axis=1)))
    ends = (int(np.argmin(axial_min)), int(np.argmax(axial_max)))
    nominal_source = data["space"]["theta90_current_moving_all_x_mm"]
    # Compare to exact original CAD extrema. Exported facets use finite resolution.
    facet_error = np.abs(np.array([axial_min[mid], axial_max[mid]]) - nominal_source)
    assert facet_error.max() < 0.05
    return {"theta_grid_deg": theta.tolist(), "phi_CAD_deg": phi,
            "moving_X_min_mm": axial_min.tolist(), "moving_X_max_mm": axial_max.tolist(),
            "theta90_facet_minus_native_abs_error_mm": facet_error.tolist(),
            "trim_extrema": [
                {"X_mm": float(values[i]), "theta_deg": float(theta[i]),
                 "B_component": extremal_roles[j, i]}
                for j, (values, i) in enumerate(zip((axial_min, axial_max), ends))
            ]}, section_points


def draw_space(space, section, output):
    plt.rcParams.update({"font.sans-serif": ["Microsoft YaHei"], "axes.unicode_minus": False})
    fig, ax = plt.subplots(figsize=(13, 5.9), dpi=175, layout="constrained")
    for name, motor in space["fixed_motor_cylinders"].items():
        lo, hi = motor["x_interval_mm"]
        radius = motor["radius_mm"]
        ax.add_patch(Rectangle((lo, 0), hi - lo, radius, fc="#dce5f2", ec="#536f90", lw=1.1))
        ax.text((lo + hi) / 2, 27, name, ha="center", va="center", color="#26384f", fontsize=13)
    central = space["central_candidate_cylinder"]
    lo, hi = central["reserved_x_mm"]
    ax.add_patch(Rectangle((lo, 0), hi - lo, central["reserved_radius_mm"], fc="#dcf0e6",
                           ec="#286c54", ls="--", lw=1.2))
    ax.text(0, 28, "中心预留", ha="center", color="#286c54", fontsize=11)
    for band in space["theta90_outboard_candidate_prisms"]:
        lo, hi = band["X_mm"]
        ax.add_patch(Rectangle((lo, 0), hi - lo, band["rX_max_mm"], fc="#ffe7ae", ec="#8c630d", lw=1.1))
        ax.annotate("外侧预留", ((lo + hi) / 2, 53), ((lo + hi) / 2, 58), ha="center", va="bottom",
                    fontsize=9, color="#80550a", arrowprops={"arrowstyle": "-", "color": "#80550a"})
    for idx, (x, r) in enumerate(section):
        ax.scatter(x, r, s=0.55, alpha=0.22, c="#804b8f", linewidths=0, zorder=3,
                   label="B 运动件网格投影 · θ=85°–95°" if idx == 0 else None)
    ax.plot(0, 0, marker="o", color="#25282c", ms=4, clip_on=False)
    ax.text(1.5, 1.5, "O", color="#25282c")
    ax.set(xlim=(-121, 121), ylim=(0, 112), xlabel="公共轴 X（mm）", ylabel="距公共轴的半径（mm）")
    ax.set_aspect("equal")
    ax.set_title("Paraxis 第二组安装参考 · 第一组 B 版的轴向与径向空间", loc="left", pad=13)
    ax.grid(color="#d8dee5", alpha=0.42, zorder=0)
    legend = ax.legend(loc="upper left", frameon=False, markerscale=5)
    legend.set_zorder(5)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(output, facecolor="white")
    plt.close(fig)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main(constraints, output):
    data = json.loads(constraints.read_text(encoding="utf-8-sig"))
    output.mkdir(parents=True, exist_ok=True)
    project = constraints.parent.parent
    mesh = constraints.parent / "B_简化几何三角面_零件局部.csv"
    path = project / "B_θ90_全过程_1度.csv"
    alpha, beta = [60.0, 60.0], [50.0, 50.0]
    phi = data["angles"]["phi_center"]
    zero = np.array([data["angles"]["phases"][role]["zero_azimuth_plus_Y"] for role in ("J2", "J4")])
    cad_path = check_cad_path(path, alpha, beta, zero)
    vertices = load_mesh_vertices(mesh, data["assembly"])
    theta = np.linspace(*data["limits"]["theta_trim_deg"], 201)
    sweep, section = space_sweep(data, vertices, theta, phi, alpha, beta)
    sources = [constraints, mesh, path, project / "B_θ90_方位行程复核.md",
               constraints.parent / "B_轴向配合复核与几何约束.md", Path(data["source"])]
    sources += sorted(project.glob("Phi_BR_*.SLDPRT"))
    digest = [{"path": str(item), "sha256": sha256(item)} for item in sources]
    baseline = {"baseline_id": "Paraxis-B-60-50-CAD-mid-v1", "alpha_deg": alpha, "beta_deg": beta,
                "units": data["units"], "frame": data["frame"], "angles_and_phases": data["angles"],
                "joints": data["joints"], "space": data["space"], "keep_regions": data["keep_regions"],
                "limits": data["limits"], "screening_model": data["screening_model"],
                "cad_path_verification": cad_path, "first_group_axial_sweep": sweep,
                "same_revision_native_mass_properties": None, "sources": digest}
    (output / "B_运动学与接口基准.json").write_text(json.dumps(baseline, ensure_ascii=False, indent=2) + "\n",
                                                   encoding="utf-8")
    draw_space(data["space"], section, output / "第二组_轴向径向空间.png")
    print("CAD errors in deg:", cad_path["max_abs_error_deg"])
    print("Theta 90 facet/native deviations in mm:", sweep["theta90_facet_minus_native_abs_error_mm"])
    print("Axial sweep extrema:", sweep["trim_extrema"])
    print("Hashed source files:", len(digest))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--constraints", type=Path, default=DEFAULT_CONSTRAINTS)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("B基准与第二组接口"))
    args = parser.parse_args()
    main(args.constraints, args.output)
