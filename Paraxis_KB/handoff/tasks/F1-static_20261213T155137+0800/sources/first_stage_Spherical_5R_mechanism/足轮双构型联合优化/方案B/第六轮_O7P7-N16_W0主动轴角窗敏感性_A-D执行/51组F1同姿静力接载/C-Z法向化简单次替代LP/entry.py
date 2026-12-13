"""Bind the signed F1 matrix to the reviewed reduction and original interface checks."""
from pathlib import Path
from time import perf_counter_ns as tick, sleep
import os
import subprocess
import sys

from gate import (ARCH, OLD, HERE, REVIEWED, AUTH_FILE, REVIEW_FILE, AUTH, REVIEW, KEY,
                  SLOT, OLD_SLOT, SEALED, LOG, OLD_MANIFEST, SOURCE_MANIFEST,
                  authorize, ensure_exited, history, log, obj, ready, register_file,
                  reserve, sha, versions, write_json)

MATRIX = "E2A722EB7F6584DAC5E85E5AFB9C5FFAAD46F32FF16AB92F57B5199F4032E2E7"
MECH_MODEL = "C_同姿冻结力学矩阵.npz"
CONTEXT = "F1同姿质量与支承接口原量.json"
CLOSE = "C-Z替代_入口验收.json"


def validate_manifest(directory, expected):
    path = directory / "交付指纹.json"
    register_file(path, expected)
    records = obj(path)
    for name, metadata in records.items():
        assert register_file(directory / name, metadata["sha256"]) == metadata, name
    return records


def dry(mode):
    if mode == "timeout":
        with reserve("empty_only", mode, "empty-timeout"):
            child = subprocess.Popen([sys.executable, "-B", "-c", "import time; time.sleep(90)"],
                                     creationflags=0x08000000)
            log("replacement_dummy_descendant", child_pid=child.pid, versions=versions())
            sleep(90)
        return
    requests = [("LP", SLOT, KEY), *(("LP", s, KEY) for s in SEALED),
                ("LP", SLOT, "other-pose"), ("root", SLOT, KEY), ("D_explicit", SLOT, KEY)]
    with reserve("empty_only", "empty", "dummy") as ident:
        assert history()[-1]["id"] == ident
        for kind, slot, key in requests:
            try:
                authorize(kind, slot, key)
            except PermissionError:
                continue
            raise AssertionError(f"empty worker escaped the one-slot gate: {(kind, slot, key)}")
    log("replacement_empty_pass", versions=versions(), blocked=len(requests))


def bind():
    new = validate_manifest(REVIEWED, SOURCE_MANIFEST)
    previous = validate_manifest(ARCH, OLD_MANIFEST)
    registration = {str(AUTH_FILE): register_file(AUTH_FILE, AUTH),
                    str(REVIEW_FILE): register_file(REVIEW_FILE, REVIEW)}
    assert len(new) == 34 and len(previous) == 22
    assert sha(REVIEWED / "联合审核报告.md") == obj(REVIEWED / "尾段持久回执.json")["report"]
    assert previous["C-Z_LP矩阵与格序.npz"]["sha256"] == MATRIX
    for name in ("mechanics.py",):
        assert new[name] == previous[name]
    import numpy as np
    import scipy
    from scipy import sparse

    # The archived certificate loaders resolve their original meter constants.
    # The reviewed reduction and its contact check remain separate immutable modules.
    sys.path[:0] = [str(ARCH), str(REVIEWED)]
    import entry_lp as old_entry
    import fixed_inputs
    import normal_cz
    import static_lp_candidate as cert

    assert Path(old_entry.__file__).resolve() == ARCH / "entry_lp.py"
    assert Path(normal_cz.__file__).resolve() == REVIEWED / "normal_cz.py"
    assert Path(cert.__file__).resolve() == REVIEWED / "static_lp_candidate.py"
    ent = obj(ARCH / "F1静力入口验收.json")
    context = obj(ARCH / CONTEXT)
    assert context["pose_key"] == ent["pose_key"] == KEY and context["fixed_wheel_gap_lower_m"] > 0.
    mass, feet = old_entry.unpack_context(context)
    assert tuple(context["twelve_axis_labels"]) == tuple(cert.AXES)
    assert max(abs(a) for a in context["twelve_axis_angles_deg"][:8]) < 51.
    assert previous[CONTEXT]["sha256"] == ent["fixed_pose_context"]
    assert previous[MECH_MODEL]["sha256"] == ent["static_assets"]["C"]
    src = fixed_inputs.Files()
    fixed = fixed_inputs.static_inputs(src)
    helpers = fixed_inputs.geometry_helpers(src)
    assert fixed["pose_key"] == KEY and fixed["raw_sha"] == context["D_F1_raw_sha256"]
    model = old_entry.model_load(ent, "C")
    full = cert.setup(model, "Z")
    with np.load(ARCH / "C-Z_LP矩阵与格序.npz", allow_pickle=False) as archived:
        mat = sparse.csr_matrix((archived["ub_values"], archived["ub_columns"], archived["ub_rows"]),
                                shape=tuple(archived["ub_shape"]))
        for live, saved in (("c", "c"), ("Aeq", "eq"), ("b", "b"), ("bub", "u")):
            assert np.array_equal(full[live], archived[saved]), live
        assert (full["Aub"].tocsr() - mat).nnz == 0
        low = [-np.inf if a is None else a for a, b in full["bounds"]]
        high = [np.inf if b is None else b for a, b in full["bounds"]]
        assert np.array_equal(low, archived["lower"]) and np.array_equal(high, archived["upper"])
        for live, saved in (("sides", "side"), ("local", "local"), ("points", "world"), ("area", "area")):
            assert np.array_equal(model[live], archived[saved]), live
    reduced = normal_cz.finite_problem(full)
    reduction = obj(REVIEWED / "原C-Z矩阵化简与系数核验.json")
    for result, saved in ((reduced.columns, "columns"), (reduced.equality_rows, "normal_equilibrium_rows"),
                          (reduced.retained_ub, "retained_rows"), (reduced.eliminated_ub, "eliminated_rows"),
                          (reduced.c, "unmodified_c")):
        assert np.array_equal(result, reduction[saved]), saved
    assert (reduced.eq.shape, reduced.ub.shape) == ((3, 697), (28, 697))
    evidence = dict(versions=versions(), registration=registration, physical_key=KEY,
                    physical_raw_sha256=context["D_F1_raw_sha256"], model_sha256=previous[MECH_MODEL]["sha256"],
                    original_matrix_sha256=MATRIX, reviewed_manifest_sha256=SOURCE_MANIFEST,
                    original_manifest_sha256=OLD_MANIFEST, registered_inputs=src.actual,
                    python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
                    full_variables=4321, reduced_variables=697, reviewed_constraints=11552,
                    wheel_gap_lower_m=context["fixed_wheel_gap_lower_m"], original_failed_id=OLD_SLOT)
    return evidence, old_entry, full, reduced, cert, normal_cz, mass, feet, helpers


def test_evidence():
    records = history()
    dryrow, = [r for r in records if r["event"] == "replacement_empty_pass" and r["versions"] == versions()]
    timer, = [r for r in records if r["event"] == "replacement_dummy_descendant" and r["versions"] == versions()]
    killed, = [r for r in records if r["event"] == "exit" and r["run"] == timer["run"]]
    old, = [r for r in map(__import__("json").loads, LOG.read_bytes().splitlines())
            if r["event"] == "reserve" and r.get("id") == OLD_SLOT]
    assert old["kind"] == "LP"
    assert killed["termination"]["code"] == 0
    assert ensure_exited(killed["pid"]) and ensure_exited(timer["child_pid"])
    assert any(r["event"] == "aborted_reserved" and r["run"] == timer["run"] for r in records)
    return dict(empty_run=dryrow["run"], timeout_run=timer["run"], stopped_pids=[killed["pid"], timer["child_pid"]])


def preflight():
    checked = test_evidence()
    with reserve("read_only", "preflight", KEY):
        bound, *_ = bind()
        evidence = write_json(CLOSE, dict(binding=bound, tests=checked, research_LP_calls=0))
    log("replacement_preflight_pass", evidence=evidence, versions=versions())
    print("Preflight accepted", evidence, "verified sources", len(bound["registered_inputs"]))


def solve():
    authorize("LP", SLOT, KEY)
    record, = [r for r in history() if r["event"] == "replacement_preflight_pass" and r["versions"] == versions()]
    assert sha(HERE / CLOSE) == record["evidence"]
    with reserve("read_only", "execute-binding", KEY):
        expected = obj(HERE / CLOSE)["binding"]
        evidence, old_entry, full, z, cert, normal, mass, feet, helpers = bind()
        assert evidence == expected
    from scipy.optimize import linprog
    deadline = int(os.environ["LIMIT_NS"])
    time_limit = min(24.5, (deadline - tick()) / 1e9 - .6)
    if time_limit <= 0.:
        raise TimeoutError("no LP time remains after same-key validation")
    with reserve("LP", SLOT, KEY, replacement_of=OLD_SLOT, method="highs-ds",
                 authorization_sha256=AUTH, original_matrix_sha256=MATRIX,
                 physical_raw_sha256=evidence["physical_raw_sha256"], max_iterations=500,
                 solver_time_limit_s=time_limit, deadline_ns=deadline) as ident:
        assert history()[-1]["id"] == ident
        outcome = linprog(z.c, A_ub=z.ub, b_ub=z.ub_rhs, A_eq=z.eq, b_eq=z.rhs,
                          bounds=z.bounds, method="highs-ds",
                          options=dict(maxiter=500, time_limit=time_limit, primal_feasibility_tolerance=1e-9,
                                       dual_feasibility_tolerance=1e-9, ipm_optimality_tolerance=1e-9))
    returned = old_entry.solver_card(outcome)
    raw = write_json("C-Z替代_求解原量.json", dict(returned, solve_id=ident, physical_key=KEY))
    log("replacement_solver_raw", status=returned["status"], iterations=returned["iterations"],
        solve_id=ident, evidence=raw)
    if not outcome.success or returned["iterations"]>500 or returned["crossover_iterations"]>500:
        raise ValueError(f"LP did not return an eligible candidate: {outcome.message}")
    original = write_json("C-Z替代_原格序未校正向量.json",
                          {"physical_key": KEY, "solve_id": ident, "full_4321": z.embed(outcome.x)})
    try:
        verdict = normal.certify_candidate(full, z, outcome.x, cert, mass, feet, helpers)
    except (ValueError, ArithmeticError) as error:
        reason = write_json("C-Z替代_候选验收拒绝.json",
                            dict(physical_key=KEY, solve_id=ident, raw_sha256=raw,
                                 original_vector_sha256=original, passed=False, reason=str(error)))
        log("replacement_candidate_rejected", solve_id=ident, evidence=reason)
        raise
    verdict.update(physical_key=KEY, solve_id=ident, raw_sha256=raw,
                   original_vector_sha256=original, matrix_sha256=MATRIX,
                   wheel_contact_count=0, wheel_gap_lower_m=evidence["wheel_gap_lower_m"])
    out = write_json("C-Z替代_原约束及接口验收.json", verdict)
    if not verdict["passed"]:
        log("replacement_candidate_rejected", solve_id=ident, evidence=out)
        raise ValueError("original certificate rejected: " + "; ".join(verdict["issues"]))
    log("replacement_C_Z_pass", solve_id=ident, physical_key=KEY, evidence=out)
    print("Verified C-Z", ident, "normal", verdict["normal"], "peak kPa", verdict["peak_pressure_kPa"],
          "capacity margin Nm", min(verdict["axis_capacity_lower_Nm"]))


if __name__ == "__main__":
    ready()
    mode, = sys.argv[1:]
    if mode in ("empty", "timeout"):
        dry(mode)
    elif mode == "preflight":
        preflight()
    elif mode == "execute":
        solve()
    else:
        raise PermissionError("unrecognized C-Z replacement entry")