"""Screen Paraxis four-angle changes against the measured B flange and joint geometry."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np


DEFAULT_CONSTRAINTS = Path(
    r"E:\solidwork_project\11_26_2026_motify\B_Theta90_Phi20_行程验证"
    r"\轴向配合与优化约束\B_四角筛选几何约束.json"
)
JOINTS = ("J2", "J4")
LINKS = ("L2", "L3")
SIDE = np.array([-1.0, 1.0])


def kinematics(alpha, beta, theta, phi):
    """Return outer joint directions, azimuths and dq/dtheta on the B branch."""
    a, b = (np.deg2rad(np.asarray(v)[..., None]) for v in (alpha, beta))
    t, p = np.deg2rad(theta), np.deg2rad(phi)
    sign = SIDE[:, None]
    cosine = (-np.cos(a) - sign * np.cos(b) * np.cos(t)) / (np.sin(b) * np.sin(t))
    with np.errstate(invalid="ignore", divide="ignore"):
        azimuth = p - np.arccos(cosine)
        gain = (sign * np.cos(b) + np.cos(a) * np.cos(t)) / (
            np.sin(b) * np.sin(t) ** 2 * np.sqrt(1 - cosine**2)
        )
    axis = np.stack(
        [sign * np.cos(b) + np.zeros_like(azimuth),
         np.sin(b) * np.cos(azimuth), np.sin(b) * np.sin(azimuth)], axis=-1
    )
    return axis, np.rad2deg(azimuth), gain


def support_requirements(beta, radii, original_radii, inner, outer, bore):
    """Required plate stock to retain the B axial support band and seat availability."""
    c0 = np.cos(np.deg2rad(50))
    s0 = np.sin(np.deg2rad(50))
    c = np.cos(np.deg2rad(beta))
    s = np.sin(np.deg2rad(beta))
    shoulder = radii * c
    # Calibrate to the measured B slab instead of imposing the rounded s endpoints.
    ring_start = (inner + bore * s0) / c0 - original_radii
    ring_end = (outer - bore * s0) / c0 - original_radii
    front_allowance = (outer - original_radii * c0) * s / s0
    rear_allowance = (original_radii * c0 - 7.70 * c0 - inner) * s / s0
    required_inner = np.minimum(shoulder + ring_start * c - bore * s,
                                shoulder - 7.70 * c - rear_allowance)
    required_outer = np.maximum(shoulder + ring_end * c + bore * s,
                                shoulder + front_allowance)
    overlap = np.maximum(0, np.minimum(ring_end, (outer - bore * s - shoulder) / c)
                         - np.maximum(ring_start, (inner + bore * s - shoulder) / c))
    return required_inner, required_outer, overlap


def point_segment_distance_squared(points, start, end):
    axis = end - start
    delta = points - start
    t = np.clip((delta @ axis) / (axis @ axis), 0, 1)
    return np.sum((delta - t[:, None] * axis) ** 2, axis=-1)


def load_mesh_vertices(path, assembly):
    vertices = {name: [] for name in assembly if not name.startswith("M")}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        next(rows)
        for row in rows:
            if row[0] in vertices:
                vertices[row[0]].append([float(value) for value in row[2:]])
    for name, points in vertices.items():
        pose = assembly[name]
        local = np.asarray(points).reshape(-1, 3)
        vertices[name] = local @ np.asarray(pose["rotation_local_to_center"]).T + pose["translation_mm"]
    return vertices


def distance_to_coaxial_cylinder(start, end, interval, radius):
    """Distance between each centerline segment and one closed coaxial cylinder."""
    axis = end - start
    lower, upper = interval

    def squared(t):
        x, y, z = (start + t[..., None] * axis).T
        dx = np.maximum(0, np.maximum(lower - x, x - upper))
        dr = np.maximum(0, np.hypot(y, z) - radius)
        return dx * dx + dr * dr

    lo, hi = np.zeros(len(start)), np.ones(len(start))
    for _ in range(42):
        left = (2 * lo + hi) / 3
        right = (lo + 2 * hi) / 3
        keep_left = squared(left) <= squared(right)
        lo, hi = np.where(keep_left, lo, left), np.where(keep_left, right, hi)
    return np.sqrt(squared((lo + hi) / 2))


def hardware_proxy(vertices, joint, direction):
    points = np.concatenate([v for name, v in vertices.items() if name.startswith(joint + "_")])
    stations = points @ direction
    radial = points - stations[:, None] * direction
    return stations.min(), stations.max(), np.linalg.norm(radial, axis=1).max()


def main(constraints, output):
    data = json.loads(constraints.read_text(encoding="utf-8-sig"))
    assembly, joints, space = (data[key] for key in ("assembly", "joints", "space"))
    limits, angles = data["limits"], data["angles"]
    theta = np.linspace(*limits["theta_trim_deg"], 401)
    mid = int(np.argmin(np.abs(theta - limits["theta_normal_deg"])))
    phi = angles["phi_center"]
    phi_limits = np.asarray(limits["delta_phi_normal_deg"])
    zero = np.array([angles["phases"][joint]["zero_azimuth_plus_Y"] for joint in JOINTS])
    radii = np.array([np.linalg.norm(joints[joint]["p_mm"]) for joint in JOINTS])
    j3 = data["keep_regions"]["J3"]
    rod_ends = np.array([j3["L2_shoulder_radius_O_mm"], j3["L3_shoulder_radius_O_mm"]])
    slabs = np.sort(np.abs([assembly[role]["aabb_world_mm"][:2] for role in ("L1", "L4")]), axis=1)
    inner, outer = slabs.T
    bore = data["keep_regions"]["J2_J4"]["bore_radius_mm"]
    outer_nose_offset = np.array([radii[i] - np.linalg.norm(data["rod_dims"][link]["start_mm"])
                                  for i, link in enumerate(LINKS)])
    vertices = load_mesh_vertices(constraints.parent / "B_简化几何三角面_零件局部.csv", assembly)
    rod_capsules = [np.sqrt(point_segment_distance_squared(vertices[link],
                    np.array(data["rod_dims"][link]["start_mm"]),
                    np.array(data["rod_dims"][link]["end_mm"]))).max() for link in LINKS]
    j3_axis = np.array(joints["J3"]["u_outward"])
    hardware = [hardware_proxy(vertices, joint, np.array(joints[joint]["u_outward"]))
                for joint in JOINTS] + [hardware_proxy(vertices, "J3", j3_axis)]
    w = np.column_stack([np.cos(np.deg2rad(theta)), np.sin(np.deg2rad(theta)) * np.cos(np.deg2rad(phi)),
                         np.sin(np.deg2rad(theta)) * np.sin(np.deg2rad(phi))])
    _, base_azimuth, base_gain = kinematics([60, 60], [50, 50], theta, phi)
    base_q = (base_azimuth[:, mid] - zero + 180) % 360 - 180
    assert np.max(np.abs(base_q - [angles["q1_center"], angles["q5_center"]])) < 1e-5
    base_speed = np.max(np.abs(base_gain))

    # The full B bore band reaches both plate planes. Over beta=40..60, the
    # outer limit rises when beta falls and the inner limit falls when beta
    # rises. With the shoulder and support band fixed, beta=50 is the only
    # feasible value per side. Scan alpha independently on that feasible set.
    alpha_grid = np.linspace(50, 75, 2501)
    _, _, alpha_gain = kinematics(np.repeat(alpha_grid[:, None], 2, axis=1), [50, 50], theta, phi)
    alpha_score = np.min(np.abs(alpha_gain), axis=(1, 2))
    alpha_speed = np.max(np.abs(alpha_gain), axis=(1, 2))
    feasible_score = np.where(alpha_speed <= base_speed + 1e-12, alpha_score, -np.inf)
    best_alpha = alpha_grid[np.argmax(feasible_score)]

    central = space["central_candidate_cylinder"]
    outside = space["theta90_outboard_candidate_prisms"]
    motors = space["fixed_motor_cylinders"]
    rows = []
    for name, angle_a, angle_b, move_shoulder in (
        ("B fixed-stock optimum", best_alpha, 50, False),
        ("62/49 fixed shoulders", 62, 49, False),
        ("65/47.2 fixed shoulders", 65, 47.2, False),
        ("70/44.6 fixed shoulders", 70, 44.6, False),
        ("64/48 moved shoulders", 64, 48, True),
        ("65/47.2 moved shoulders", 65, 47.2, True),
        ("70/44.6 moved shoulders", 70, 44.6, True),
    ):
        current_radii = radii.copy()
        if move_shoulder:
            req_inner, _, _ = support_requirements(angle_b, radii, radii, inner, outer, bore)
            current_radii += (inner - req_inner) / np.cos(np.deg2rad(angle_b))
        req_inner, req_outer, ring_overlap = support_requirements(
            angle_b, current_radii, radii, inner, outer, bore
        )
        axes, azimuth, gain = kinematics([angle_a] * 2, [angle_b] * 2, theta, phi)
        assert np.all(gain[0] < 0) and np.all(gain[1] > 0)
        q = (azimuth - zero[:, None] + 180) % 360 - 180
        rod_starts_xyz = axes * (current_radii - outer_nose_offset)[:, None, None]
        rod_ends_xyz = -w * rod_ends[:, None, None]
        links = [(role, rod_starts_xyz[i], rod_ends_xyz[i], rod_capsules[i])
                 for i, role in enumerate(LINKS)]
        for i, axis in enumerate((axes[0], axes[1], -w)):
            lo, hi, radius = hardware[i]
            radius_shift = current_radii[i] - radii[i] if i < 2 else 0.0
            role = ("J2 hardware", "J4 hardware", "J3 hardware")[i]
            links.append((role, axis * (lo + radius_shift), axis * (hi + radius_shift), radius))

        def proxy_gap(interval, radius, theta90=False):
            values = []
            for role, start, end, envelope_radius in links:
                sampled_theta = theta
                if theta90:
                    start, end = start[mid:mid + 1], end[mid:mid + 1]
                    sampled_theta = theta[mid:mid + 1]
                distances = distance_to_coaxial_cylinder(start, end, interval, radius)
                closest = int(np.argmin(distances))
                values.append((distances[closest] - envelope_radius, role, sampled_theta[closest]))
            return min(values)

        outer_margin = float(np.min(outer - req_outer))
        inner_margin = float(np.min(req_inner - inner))
        # Free gaps apply to rods and hardware; intended flange/motor mount contacts are excluded.
        motor_gap, motor_role, motor_theta, motor_name = min(
            (*proxy_gap(motor["x_interval_mm"], motor["radius_mm"]), key)
            for key, motor in motors.items()
        )
        center_gap = proxy_gap(central["reserved_x_mm"], central["reserved_radius_mm"])[0]
        outside_gap = min(proxy_gap(band["X_mm"], band["rX_max_mm"], theta90=True)[0] for band in outside)
        rows.append(dict(
            case=name, alpha_deg=angle_a, beta_deg=angle_b,
            correction_torque_over_T=np.min(np.abs(gain)), speed_ratio=np.max(np.abs(gain)),
            L2_shoulder_chord_mm=np.linalg.norm(rod_starts_xyz[0, mid] - rod_ends_xyz[0, mid]),
            L3_shoulder_chord_mm=np.linalg.norm(rod_starts_xyz[1, mid] - rod_ends_xyz[1, mid]),
            J2_radius_mm=current_radii[0], J4_radius_mm=current_radii[1],
            B_support_retained_mm=np.min(ring_overlap),
            thickness_addition_outboard_lower_bound_mm=max(0, -outer_margin),
            thickness_addition_inboard_lower_bound_mm=max(0, -inner_margin),
            rod_hardware_motor_clearance_proxy_mm=motor_gap,
            limiting_motor=motor_name, limiting_moving_part=motor_role, limiting_motor_theta_deg=motor_theta,
            rod_hardware_central_reserve_clearance_proxy_mm=center_gap,
            rod_hardware_outside_reserve_clearance_proxy_at_theta90_mm=outside_gap,
            J1_normal_min_deg=q[0, mid] + phi_limits[0], J1_normal_max_deg=q[0, mid] + phi_limits[1],
            J5_normal_min_deg=q[1, mid] + phi_limits[0], J5_normal_max_deg=q[1, mid] + phi_limits[1],
            J1_trim_plus_phi_min_deg=q[0].min() + phi_limits[0],
            J1_trim_plus_phi_max_deg=q[0].max() + phi_limits[1],
            J5_trim_plus_phi_min_deg=q[1].min() + phi_limits[0],
            J5_trim_plus_phi_max_deg=q[1].max() + phi_limits[1],
        ))

    with output.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f"{value:.6f}" if isinstance(value, (float, np.floating)) else value
                             for key, value in row.items()})
    print(f"B q center = {base_q}, speed cap = {base_speed:.9f}")
    print(f"Rod capsule radii based on B facets: {rod_capsules}")
    print(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--constraints", type=Path, default=DEFAULT_CONSTRAINTS)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("four_angle_screen.csv"))
    args = parser.parse_args()
    main(args.constraints, args.output)
