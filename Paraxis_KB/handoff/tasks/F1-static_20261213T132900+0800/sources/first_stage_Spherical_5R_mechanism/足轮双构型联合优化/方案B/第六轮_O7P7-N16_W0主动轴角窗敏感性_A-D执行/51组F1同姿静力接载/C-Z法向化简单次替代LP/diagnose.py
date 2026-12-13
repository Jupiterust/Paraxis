"""Read-only bound localization and interface audit of the rejected, saved vector."""
from pathlib import Path
import json
from gate import HERE, KEY, history, log, obj, ready, reserve, sha, write_json
from entry import bind


def main():
    ready()
    with reserve("read_only", "close-bound-and-ports", KEY):
        import numpy as np
        record, = [r for r in history() if r["event"] == "replacement_candidate_rejected"]
        target = HERE / "C-Z替代_原约束及接口验收.json"
        assert sha(target) == record["evidence"]
        verdict = obj(target)
        assert verdict["physical_key"] == KEY and not verdict["passed"] and record["solve_id"] == verdict["solve_id"]
        registration, _, lp, _, cert, _, mass, feet, helpers = bind()
        assert registration == obj(HERE / "C-Z替代_入口验收.json")["binding"]
        vector = np.asarray(verdict["full_corrected"])
        uncertainty = np.r_[np.asarray(verdict["component_guard_N"]).ravel(), 0.]
        lo = np.array([-np.inf if a is None else a for a, b in lp["bounds"]])
        hi = np.array([np.inf if b is None else b for a, b in lp["bounds"]])
        guard = uncertainty + 32 * np.finfo(float).eps * abs(vector)
        guard[(lo == 0.) & (hi == 0.)] = 0.
        folded = np.vstack((lo-vector+guard, vector-hi+guard))
        assert float(np.max(folded)) == verdict["robust_original_LP_bound_overrun"]
        m = lp["m"]
        hits = []
        for sense, idx in np.argwhere(folded > 1e-7):
            cell, channel = divmod(int(idx), 3)
            assert cell < 1440 and channel == 2
            hits.append(dict(bound=("lower", "upper")[sense], zero_based_original_column=int(idx),
                             zero_based_original_cell=cell, physical_foot=("L", "R")[m["sides"][cell]],
                             normal_N=vector[idx], bound_N=(lo, hi)[sense][idx],
                             robust_roundoff_and_correction_N=guard[idx], overrun_N=folded[sense,idx],
                             area_m2=m["area"][cell], local_m=m["local"][cell],
                             guarded_physical_pressure_slack_N=lp["pressure"][cell]-vector[idx]-guard[idx]))
        contacts = dict(verdict)
        for name in ("foot_grid_force_N", "twelve_axis_effort_Nm"):
            contacts[name] = np.asarray(contacts[name])
        contacts["issues"] = list(contacts["issues"])
        interfaces = cert.certify_ports(lp, contacts, mass, feet, helpers)
        assert not interfaces["passed"]
        digest = write_json("C-Z替代_拒绝向量边界及承力诊断.json",
            dict(physical_key=KEY, solve_id=record["solve_id"], candidate_sha256=record["evidence"],
                 uses_already_corrected_vector=True, correction_calls=0, new_LP=0,
                 c_z_pass=False, offending_bounds=hits, signed_tolerance_N=1.e-7,
                 robust_original_inequality_overrun=verdict["robust_original_LP_row_overrun"],
                 certified_original_bound_overrun_N=verdict["robust_original_LP_bound_overrun"],
                 interface_issues=[i for i in interfaces["issues"] if i not in verdict["issues"]],
                 N16_part_force_check=interfaces["N16_part_force_check"]))
        log("replacement_same_vector_diagnostics", solve_id=record["solve_id"], evidence=digest)
        print("Same-vector diagnostics", digest, "offending original bounds", len(hits),
              "additional interface issues", len(interfaces["issues"])-len(verdict["issues"]))


if __name__ == "__main__":
    main()