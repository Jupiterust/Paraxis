"""Package A. Bind archived data after running no-solve entry checks."""
from datetime import datetime, timezone, timedelta
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import os
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

OUT = Path(__file__).resolve().parent
PACKAGE = OUT.parent
ROOT = PACKAGE.parent
TASK_SHA = "3BA0BD59855FB6FA89B84DA19E0E0AE0ADB0D87C172CBCF57056C18F8092C48C"
NOTE_SHA = "B14170EF484F658F9CA12623700E582CE288AAB26CC652884B5D01780B5846AB"
TAPE = OUT / "A包持久流水.jsonl"
AUTH = OUT / "JP原始执行授权摘录.md"
KEY = "A/F1/+16mm/W0/51"
COST = dict(LP=0, nonlinear_roots=0, poses=0, corrections=0, case_blends=0)
BILL_TOTAL = 12530
AUDIT1 = "分析Agent1_F1同姿双后端完整格力载荷交接验收_正式任务书v1.0_签批意见.md"


def write_json(out, value):
    with out.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())


def jread(path):
    return json.loads(path.read_bytes())


def info(path):
    b = path.read_bytes()
    return dict(bytes=len(b), sha256=sha256(b).hexdigest().upper())


def journal(path, event, *, new=False, **payload):
    now = datetime.now(timezone(timedelta(hours=8))).isoformat(timespec="milliseconds")
    data = dict(event=event, local_time=now, monotonic_ns=perf_counter_ns(), **payload)
    with path.open("x" if new else "a", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(data, ensure_ascii=False, allow_nan=False) + "\n")
        handle.flush()
        os.fsync(handle.fileno())


def persisted_run(path, kind, action):
    journal(path, "operation_reserved", operation=kind)
    value = action()
    journal(path, "operation_finished", operation=kind)
    return value


class ProhibitedOperation(PermissionError):
    pass


def deny(*args, **kwargs):
    raise ProhibitedOperation("LP, root solving and correction have zero allowance in A")


def expect_error(fn, error):
    try:
        fn()
    except error:
        return
    raise AssertionError(f"expected rejection {error.__name__}")


def require_match(model, end):
    for field in ("matrix_id", "materials", "physical_key"):
        if model[field] != end[field]:
            raise ValueError(field)


def require_strict_zero(vector, error, zero_columns):
    if any(vector[j] != 0 or error[j] != 0 for j in zero_columns):
        raise ValueError("strict-zero component or its error is nonzero")


def bound_excess(value, error, limit, *, lower):
    if lower:
        return limit - value + error
    return value - limit + error


def synthetic(optimize, native, static):
    checks = []
    for name, fn in (
        ("LP", optimize.linprog), ("native_HiGHS_run", native._Highs.run),
        ("roots", optimize.root), ("scalar_roots", optimize.root_scalar),
        ("correction", static.correct),
    ):
        expect_error(fn, ProhibitedOperation)
        checks.append(name + "_blocked")
    model = dict(matrix_id="matrix_C", materials=(8, 3), physical_key="synthetic_frozen")
    require_match(model, model.copy())
    for field, bad in (("matrix_id", "matrix_D"), ("materials", (3, 8)), ("physical_key", "other")):
        expect_error(lambda: require_match(model, dict(model, **{field: bad})), ValueError)
        checks.append(field + "_mismatch_rejected")
    require_strict_zero([0, 2], [0, 1], [0])
    for vec, error in (([1, 2], [0, 1]), ([0, 2], [1, 1])):
        expect_error(lambda: require_strict_zero(vec, error, [0]), ValueError)
    checks.append("strict_zero_checks_value_and_error")

    tol = Fraction(1, 10**7)
    delta = Fraction(1, 10**20)
    assert bound_excess(tol, 0, 0, lower=False) <= tol
    assert bound_excess(tol + delta, 0, 0, lower=False) > tol
    assert bound_excess(-tol, 0, 0, lower=True) <= tol
    assert bound_excess(-tol, delta, 0, lower=True) > tol
    assert bound_excess(tol, delta, 0, lower=False) > tol
    assert not Fraction(0) > 0 and Fraction(1, 2**100) > 0
    checks.append("inclusive_work_tolerance_and_strict_positive_lower_bound")

    parameter = Fraction(1, 3)
    parameter_float = Fraction(float(parameter))
    exact = (1 - parameter) * Fraction(7) + parameter * Fraction(8)
    floated = Fraction((1 - float(parameter)) * 7 + float(parameter) * 8)
    parameter_effect = abs(parameter_float - parameter)
    roundoff = abs(floated - ((1 - parameter_float) * 7 + parameter_float * 8))
    assert parameter_effect > 0 and roundoff > 0
    assert abs(floated - exact) <= parameter_effect + roundoff
    assert ((1 - Fraction(1, 2)) * 7 + Fraction(1, 2) * 8) == Fraction(15, 2)
    checks.append("parameter_representation_and_snapshot_roundoff")

    with TemporaryDirectory(dir=OUT) as temp:
        d = Path(temp)
        unwritable_as_file = d / "target_is_directory"
        unwritable_as_file.mkdir()
        effects = []
        expect_error(lambda: persisted_run(unwritable_as_file, "synthetic", lambda: effects.append(1)), OSError)
        assert not effects
        good_tape = d / "valid.jsonl"
        assert persisted_run(good_tape, "synthetic", lambda: 3) == 3
        assert [json.loads(line)["event"] for line in good_tape.read_text(encoding="utf8").splitlines()] == [
            "operation_reserved", "operation_finished"]
    checks.append("journal_failure_prevents_operation")
    return checks


def check_approval(task):
    a1 = PACKAGE / AUDIT1
    body = a1.read_text(encoding="utf-8-sig")
    assert TASK_SHA in body and "APPROVED" in body
    # An exact-scope artifact can support an approval. A general mention of Agent 2
    # or an approval for a previous static endpoint cannot serve this purpose.
    candidates = [p for p in sorted(PACKAGE.glob("*.md"))
                  if ("分析Agent2" in p.name or "原项目分析Agent2" in p.name) and "签批" in p.name]
    accepted = [p for p in candidates if TASK_SHA in p.read_text(encoding="utf-8-sig")
                and "APPROVED" in p.read_text(encoding="utf-8-sig")]
    return dict(task=task.name, task_sha256=TASK_SHA, JP=info(AUTH),
                analysis_Agent_1=dict(path=a1.name, **info(a1)),
                analysis_Agent_2=[dict(path=p.name, **info(p)) for p in accepted],
                three_party_approval_confirmed=bool(accepted))


def bind_preflight(pf, supplement):
    registry = jread(PACKAGE / "F1双后端格力交接_依赖指纹.json")
    assert len(registry) == 346
    checks = {}
    for name, expected in registry.items():
        p = ROOT / name
        actual = info(p)
        assert all(actual[k] == expected[k] for k in actual), p
        checks[name] = dict(expected={k: expected[k] for k in actual}, actual=actual, matched=True)
    context = jread(ROOT / "F1同姿质量与支承接口原量.json")
    entry = jread(ROOT / "F1静力入口验收.json")
    assert context["pose_key"] == entry["pose_key"] == KEY == pf.KEY
    assert context["mass"]["mass_kg"] == 15 and [f["distal_n16_package_kg"] for f in context["feet"]] == [.65, .65]
    assert context["fixed_wheel_gap_lower_m"] > 0
    assert info(ROOT / "F1同姿质量与支承接口原量.json")["sha256"] == entry["fixed_pose_context"]
    assert entry["guards"] == jread(PACKAGE / "F1双后端格力交接_只读预检.json")["original_insets"]
    assert entry["static_assets"]["C"] != entry["static_assets"]["D"]
    assert supplement["row_0"] == 11541 and supplement["row_affine_endpoint_upper"]["upper"] < 1e-7
    assert supplement["query_C_D"]["physical_axis_world"] == [0,0,1]
    assert len(supplement["query_C_D"]["active_cell_local_indices"]) == 696
    backs = {}
    book = pf.Inputs()
    for backend in ("C", "D"):
        try:
            zero = pf.endpoint(book, backend+"-Z", pf.SPEC[backend+"-Z"])
            positive = pf.endpoint(book, backend+"-P", pf.SPEC[backend+"-P"])
            cards = pf.bind_backend(book, backend, zero, positive, entry["static_assets"][backend])
            for name, ep in (("Z",zero),("P",positive)):
                card, m, x, e, result, vector, bill = ep
                assert list(result["axis_names"]) == context["twelve_axis_labels"]
                assert len(x) == len(e) == 4321 and e[-1] >= 0.
                assert bill["physical_key"] == KEY
                if name == "Z":
                    assert card["right_interval"] == [0., 0.]
            if backend == "C":
                assert positive[5]["endpoint_C_Z_sha256"] == zero[0]["vector_sha256"]
                assert positive[5]["ratio"] == .4 and zero[5]["correction"]["columns"] == [62,230,1241]
            else:
                assert zero[5]["correction"]["columns"] == [0,1,2,3,5,62]
                assert positive[5]["correction"]["columns"] == [0,1,2,3,5,62]
                assert positive[6]["cumulative"] == BILL_TOTAL
                assert positive[6]["arithmetic_corrections"] == 1
                raw = jread(ROOT / "D-P原预留槽独立正载/D-P_求解原量.json")
                assert raw["call_id"] == positive[5]["call_id"] == positive[4]["call_id"]
            backs[backend] = dict(technical_binding_pass=True, structure=cards, zero=zero[0], positive=positive[0])
        except (AssertionError, OSError, KeyError, ValueError) as exc:
            backs[backend] = dict(technical_binding_pass=False, stop=repr(exc))
        journal(TAPE,"backend_binding_finished",backend=backend,passed=backs[backend]["technical_binding_pass"])
    write_json(OUT / "A包原件指纹复核.json", checks)
    return dict(physical_key=KEY, mass_kg=context["mass"]["mass_kg"], per_foot_N16_kg=.65,
                wheel_gap_lower_m=context["fixed_wheel_gap_lower_m"], original_insets=entry["guards"],
                registered_dependencies=len(checks), backends=backs)


def main():
    assert __debug__, "validation requires Python assertions"
    start = perf_counter_ns()
    task, = PACKAGE.glob("Paraxis_*待三方签批.md")
    assert info(task) == dict(bytes=17341,sha256=TASK_SHA)
    journal(TAPE, "package_A_started", new=True, task_sha256=TASK_SHA, authorized_instruction=info(AUTH),
            script=info(Path(__file__)), requested_scope="A package", budget=COST, cumulative_before=BILL_TOTAL)
    approval = check_approval(task)
    journal(TAPE, "authorization_binding", **approval)
    try:
        from scipy import optimize
        from scipy.optimize import _linprog_highs
        from scipy.optimize._highspy import _core

        sys.path.insert(0, str(ROOT))
        import static_lp
        optimize.linprog = _linprog_highs._highs_wrapper = _core._Highs.run = deny
        optimize.root = optimize.root_scalar = optimize.fsolve = optimize.least_squares = deny
        static_lp.correct = deny
        checks = persisted_run(TAPE, "synthetic_no_case_data", lambda: synthetic(optimize,_core,static_lp))
        write_json(OUT / "A包合成验收.json", dict(passed=True, checks=checks, actual_case_data=False,
                                             preflight_code=info(Path(__file__)), synthetic_forbidden_attempts=5, **COST))

        def register():
            registries = {}
            for name in ("送审指纹.json", "A-B-C技术补充_交付指纹.json"):
                registry = jread(PACKAGE / name)
                for path, expected in registry.items():
                    assert info(PACKAGE / path) == expected, path
                registries[name] = dict(info(PACKAGE / name), members=len(registry))
            note, = PACKAGE.glob("*A-B-C技术补充与审核答复.md")
            assert info(note)["sha256"] == NOTE_SHA
            sys.path.insert(0,str(PACKAGE))
            import preflight
            result = bind_preflight(preflight,jread(PACKAGE / "A_B只读原量及接口几何.json"))
            result["registries"] = registries
            result["runtime_sources"] = {
                p.name:info(p) for p in (Path(__file__), Path(preflight.__file__), Path(static_lp.__file__))
            }
            return result

        bound = persisted_run(TAPE, "read_only_frozen_binding", register)
    except Exception as error:
        journal(TAPE, "A_package_stop", error=repr(error), actual=COST, cumulative=BILL_TOTAL)
        raise
    release = {name:dict(technically_bound=status["technical_binding_pass"],
                         release_recorded=False)
               for name,status in bound["backends"].items()}
    stop_reason = ("A only, pending matching independent Agent 2 record" if not approval["three_party_approval_confirmed"]
                   else "A only, technical binding completed")
    result = dict(bound, authorization=approval, synthetic_pass=True, packages_B_C=release,
                  work_seconds=(perf_counter_ns()-start)/1e9, actual=COST,
                  cumulative=BILL_TOTAL, remaining=24000-BILL_TOTAL, stop_reason=stop_reason)
    write_json(OUT / "A包验收与放行状态.json",result)
    journal(TAPE, "A_package_close", result=info(OUT / "A包验收与放行状态.json"),
            further_package_released=False, actual=COST, cumulative=BILL_TOTAL, elapsed_seconds=result["work_seconds"])
    print("A",release,"registered",bound["registered_dependencies"],"approval",approval["three_party_approval_confirmed"])


if __name__ == "__main__":
    main()
