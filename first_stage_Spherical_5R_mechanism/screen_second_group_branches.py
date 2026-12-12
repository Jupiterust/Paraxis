"""Compare second-group assembly branches along the current planar motion reference."""

import csv
import json
from pathlib import Path

import numpy as np

from screen_four_angles import kinematics


ROOT = Path(__file__).resolve().parent
MOTION = ROOT / "800mm站立筛选" / "E离地50mm"
BASELINE = ROOT / "B基准与第二组接口" / "B_运动学与接口基准.json"
PLATE_THICKNESS_MM = 6.0


def azimuth_lead(alpha, beta):
    """Absolute lead of each outer passive axis relative to the physical output at theta=90."""
    return np.rad2deg(np.arccos(np.cos(np.deg2rad(alpha)) / np.sin(np.deg2rad(beta))))


def angular_separation(angle):
    return np.abs((angle + 180) % 360 - 180)


def main():
    baseline = json.loads(BASELINE.read_text(encoding="utf-8"))
    with (MOTION / "第二组_平面行程基准.csv").open(encoding="utf-8-sig", newline="") as stream:
        motion = list(csv.DictReader(stream))
    if not all(float(row["theta1_deg"]) == float(row["theta2_deg"]) == 90 for row in motion):
        raise ValueError("This branch comparison assumes both output inclinations are 90 degrees")
    gamma1, gamma2 = (np.array([float(row[key]) for row in motion])
                      for key in ("gamma1_deg", "gamma2_deg"))
    baseline_lead = azimuth_lead(baseline["alpha_deg"][0], baseline["beta_deg"][0])
    measured_phase = baseline["angles_and_phases"]["phases"]["J2"]["current_azimuth_plus_Y"]
    _, measured_y, measured_z = baseline["joints"]["J3"]["u_outward"]
    measured_output = np.rad2deg(np.arctan2(measured_z, measured_y))
    assert angular_separation(measured_phase - measured_output - baseline_lead) < 1e-4
    motors = baseline["space"]["fixed_motor_cylinders"]
    faces = np.array([abs(motors["M3"]["x_interval_mm"][1]), motors["M4"]["x_interval_mm"][0]])
    plate_midpoint_x = float(np.mean(faces) - PLATE_THICKNESS_MM / 2)
    motor_radius = motors["M3"]["radius_mm"]
    bore_radius = baseline["keep_regions"]["J2_J4"]["bore_radius_mm"]

    results = []
    for alpha, beta in ((70, 40), (65, 45), (60, 50), (55, 55)):
        lead = azimuth_lead(alpha, beta)
        same_branch = angular_separation(gamma2 + lead - gamma1 - baseline_lead)
        reversed_branch = angular_separation(gamma2 - lead - gamma1 - baseline_lead)
        closest = int(np.argmin(reversed_branch))
        b = np.deg2rad(beta)
        radial_offset = plate_midpoint_x * np.tan(b)
        _, _, gain = kinematics([alpha] * 2, [beta] * 2, np.array([90.0]), 0.0)
        same_det = abs(gain[0, 0] - gain[1, 0])
        mixed_det = abs(gain[0, 0] + gain[1, 0])
        assert same_det > 0 and mixed_det < 1e-12
        results.append(dict(
            alpha_deg=alpha, beta_deg=beta, lead_at_theta90_deg=lead,
            ideal_theta_reach_min_deg=180-alpha-beta, ideal_theta_reach_max_deg=alpha+beta,
            same_branch_min_projected_axis_separation_deg=same_branch.min(),
            reversed_branch_min_projected_axis_separation_deg=reversed_branch.min(),
            reversed_branch_min_path=motion[closest]["path"],
            reversed_branch_min_path_distance_mm=motion[closest]["distance_mm"],
            bore_mid_axis_radius_from_X_mm=radial_offset,
            bore_mid_axis_minus_motor_radius_mm=radial_offset-motor_radius,
            whole_circumference_bore_axial_upper_bound_mm=(PLATE_THICKNESS_MM-2*bore_radius*np.sin(b))/np.cos(b),
            same_branch_abs_inv_jacobian_det_at_theta90=same_det,
            mixed_branch_abs_inv_jacobian_det_at_theta90=mixed_det,
        ))
    output = MOTION / "第二组_四角与装配分支预筛.csv"
    with output.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows({key: f"{value:.6f}" if isinstance(value, (float, np.floating)) else value
                          for key, value in row.items()} for row in results)
    print(f"Compared branches at {len(motion)} planar poses. {output}")


if __name__ == "__main__":
    main()
