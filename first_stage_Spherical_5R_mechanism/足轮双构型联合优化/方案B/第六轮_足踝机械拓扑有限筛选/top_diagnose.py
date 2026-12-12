"""Recheck the best partial unload at fixed poses with nested physical constraints."""
from top_model import *


def main():
    ledger = Ledger("verify", "末帧约束归因")
    path = n.read_json(HERE / "三十三节点连续配载复验.json")
    baseline = n.read_json(HERE / "十七节点连续配载复验.json")
    models = {entry["name"]: entry for entry in n.read_json(HERE / "六概念固定筛选.json")}
    records = []
    with free_roll_model():
        law, neutral = d.setup()
        design, scenario, feet = cam_case(CASES[0])
        for item in path:
            name = item["hardware"]
            selected = [(item["frames"][-1], "dense_prefix_end")]
            if not item["full_E0_to_E1_horizon"]:
                source = next(r for r in baseline if r["hardware"] == name and r["label"] in item["label"])
                selected.append((source["frames"][-1], "first_17_node_failure"))
            for frame, label in selected:
                v = BYNAME[name]
                param = np.array(models[name]["mechanical_parameters"])
                home = np.array(models[name]["distance_reference_m"])
                pose = n.pose_state(design, scenario, feet, frame["pose"], v.topology, law, neutral)
                base, state, _ = pressure_system(pose, design, v, law, ("E", "E"))
                physical, torque, remote, _, _ = bind_ankle(base, state, v, param, home)
                ankle_row_start = base["ub"].shape[0]
                cost = physical["force"][0, 0, 2].copy()
                cost[-1] = 1e-5
                ankle_indices = list(range(ankle_row_start, ankle_row_start + 8))
                modes = (
                    ("physical", []),
                    ("without_left_roll_pitch", [ankle_indices[k] for k in (0, 1, 4, 5)]),
                    ("without_right_roll_pitch", [ankle_indices[k] for k in (2, 3, 6, 7)]),
                    ("ideal_ankle_reaction", ankle_indices),
                )
                checks = {}
                for mode, removed in modes:
                    keep = [i for i in range(physical["ub"].shape[0]) if i not in removed]
                    model = dict(physical, ub=physical["ub"][keep], u=physical["u"][keep])
                    fit = ledger.lp(f"{name}/{label}/{mode}", model, cost)
                    row = n.metrics(model, fit)
                    if fit.success:
                        row["left_normal_N"] = float(row["forces_N"][0][0][2])
                        row["shoe_axis_residual_Nm"] = np.asarray(row["physical_torque_on_foot_Nm"]) - torque
                    checks[mode] = row
                # With flat feet and no other support, a single right foot
                # requires the COM projection inside the right foot's CoP rectangle.
                local_cg = (base["cm"] - state["stance"][1]) @ state["orientation"][1]
                cop_margin_mm = 1000 * min(local_cg[0] + .145, .025 - local_cg[0],
                                           local_cg[1] + .045, .045 - local_cg[1])
                records.append(dict(hardware=name, event=label, source_step=frame["step"],
                                    right_sole_CoP_geometry_margin_mm=cop_margin_mm,
                                    cg_right_sole_local_m=local_cg, checks=checks,
                                    interpretation="constraint ablation at identical posture without sequential force limits"))
    dump("卸载末帧同姿态约束归因.json", records)
    print("diagnostic calls", ledger.count)


if __name__ == "__main__":
    main()

