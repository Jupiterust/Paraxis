"""Verify the archived D-P return once without starting a solver."""
from pathlib import Path
import json
import re
import sys
from uuid import uuid4

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "D-P原预留槽独立正载"
RAW_NAME = "D-P_求解原量.json"
MATRIX_NAME = "D-P_原矩阵与格序.npz"
RAW_SHA = "A83185A6B24C75FC32AA12850A61F6431EB383EFE1D8B3DD68AF45A926F6A0CF"
MATRIX_SHA = "81E471B49CA84FE9022801D6A9102DCAD4F7A10BFC839B584EF84510708C6678"
FROZEN_SHA = "316A650C37C8698AD38AA1EC3E60A7CCD9F88730C92DE61747E25194D64BD4BA"
CALL_ID = "48a640dbe139411e92e36dcb949f1538"
TAPE = HERE / "D-P同键回验流水.jsonl"
MARK = HERE / "D-P同键回验_一次执行预占.json"
TOTAL = 12530

sys.path.insert(0, str(ORIGINAL))
import worker as original

fp, obj, rows = original.fp, original.obj, original.rows


def save(name, data):
    old_dir = original.HERE
    original.HERE = HERE
    try:
        return original.save(name, data)
    finally:
        original.HERE = old_dir


def event(name, **data):
    original.append(TAPE, name, **data)


def encode_aux(value):
    from scipy.optimize._highspy._core import HighsDebugLevel, ObjSense
    if type(value) in (HighsDebugLevel, ObjSense):
        return {"enum_type": type(value).__name__, "name": value.name, "value": int(value.value)}
    raise TypeError(f"unsupported auxiliary type {type(value).__name__}")


def enforce_zero_lp():
    from scipy import optimize
    from scipy.optimize import _linprog_highs
    from scipy.optimize._highspy import _core

    def blocked(*args, **kwargs):
        event("LP_attempt_blocked", LP=0)
        raise PermissionError("this review has zero new LP allowance")
    optimize.linprog = blocked
    _linprog_highs._highs_wrapper = blocked
    _core._Highs.run = blocked
    assert optimize.linprog is _linprog_highs._highs_wrapper is _core._Highs.run is blocked


def synthetic_check():
    from scipy.optimize._highspy._core import HighsDebugLevel, ObjSense
    debug_levels = {k: v for k, v in HighsDebugLevel.__members__.items() if k == v.name}
    fixture = {"options": {"debug_levels": debug_levels,
                           "sense": ObjSense.kMinimize, "run_crossover": "off"}}
    encoded = json.loads(json.dumps(fixture, default=encode_aux, allow_nan=False))
    expected_levels = {name: {"enum_type": "HighsDebugLevel", "name": name, "value": val}
                       for val, name in enumerate(("kHighsDebugLevelNone", "kHighsDebugLevelCheap",
                                                   "kHighsDebugLevelCostly", "kHighsDebugLevelExpensive"))}
    assert encoded["options"]["debug_levels"] == expected_levels
    assert encoded["options"]["sense"] == {"enum_type": "ObjSense", "name": "kMinimize", "value": 1}
    assert encoded["options"]["run_crossover"] == "off"
    try:
        json.dumps({"unsupported": object()}, default=encode_aux)
    except TypeError:
        rejected = True
    else:
        raise AssertionError("unregistered metadata unexpectedly encoded")
    path = "合成配置序列化验收.json"
    digest = save(path, dict(passed=True, source="synthetic typed configuration", LP=0,
                             unsupported_type_rejected=rejected, encoded=encoded))
    assert fp(HERE / path)["sha256"] == digest
    assert obj(HERE / path)["encoded"] == encoded
    return digest


def bind():
    import numpy as np
    from scipy.sparse import csr_matrix

    manifest = obj(ORIGINAL / "交付指纹.json")
    assert all(fp(ORIGINAL / name) == wanted for name, wanted in manifest.items())
    raw_path = ORIGINAL / RAW_NAME
    matrix_path = ORIGINAL / MATRIX_NAME
    assert fp(raw_path)["sha256"] == RAW_SHA
    assert fp(matrix_path)["sha256"] == MATRIX_SHA
    raw = obj(raw_path)
    assert raw["physical_key"] == original.KEY and raw["call_id"] == CALL_ID
    assert raw["D_matrix_sha256"] == MATRIX_SHA
    assert raw["archived_physical_mechanics_sha256"] == FROZEN_SHA
    assert raw["strict_solver_gate"]["passed"] and raw["success"] and raw["status"] == 0
    assert raw["explicit_frontend_crossover_nit"] == 0
    counter = raw["native_counters"]
    assert counter == dict(ipm_nit=13, simplex_nit=0, crossover_nit=0)
    calls = rows(ORIGINAL / "D-P_调用流水.jsonl")
    reserve, returned, record = calls
    assert [v["event"] for v in calls] == ["reserve", "return", "raw_return"]
    assert all(v["id"] == CALL_ID for v in calls)
    assert reserve["method"] == "highs-ipm" and reserve["run_crossover"] == "off"
    assert reserve["matrix_sha256"] == MATRIX_SHA
    assert returned["status"] == "returned" and record["evidence"] == RAW_SHA
    console = (ORIGINAL / "D-P_原生控制台.txt").read_text(encoding="utf8")
    assert re.search(r"^ *Status crossover:\s+not run\s*$", console, re.M)
    assert "unsupported auxiliary type HighsDebugLevel" in console
    receipt = obj(ORIGINAL / "D-P_外层监督回执.json")
    assert receipt["passed_deadline"] and receipt["tree_confirmed"] and receipt["actual_LP_reservations"] == 1
    assert receipt["whole_tree_confirmation_ns"] <= receipt["original_deadline_ns"]
    assert receipt["math_total"] == TOTAL and receipt["worker_exit_code"] != 0
    bill = obj(ORIGINAL / "D-P_调用账.json")
    assert bill["cumulative"] == TOTAL and bill["remaining"] == 24000 - TOTAL
    assert bill["calls"] == 1 and bill["arithmetic_corrections"] == 0 and not bill["static_certificate_started"]
    x = np.asarray(raw["x"])
    assert x.shape == (4321,) and np.all(np.isfinite(x))

    card, lp, lo, hi, _, cert, weight, feet, helpers, cp = original.bind()
    before = obj(ORIGINAL / "D-P_入口核验.json")
    assert card["sources"] == before["sources"] and card["runtime"] == before["runtime"]
    assert card["independent_archive"] == before["independent_archive"]
    assert card["independent_archive"]["independent_D_source_sha256"] == FROZEN_SHA
    assert card["physical_key"] == original.KEY and lp["m"]["mode"] == "D"
    with np.load(matrix_path, allow_pickle=False) as fixed:
        for name, actual in (("eq", lp["Aeq"]), ("b", lp["b"]), ("u", lp["bub"]), ("c", lp["c"]),
                             ("lower", lo), ("upper", hi), ("side", lp["m"]["sides"]),
                             ("local", lp["m"]["local"]), ("world", lp["m"]["points"]),
                             ("area", lp["m"]["area"])):
            assert np.array_equal(fixed[name], actual), name
        u = csr_matrix((fixed["ub_values"], fixed["ub_columns"], fixed["ub_rows"]),
                       shape=tuple(fixed["ub_shape"]))
        assert u.shape == (11553, 4321) and (u - lp["Aub"]).nnz == 0
    input_card = {"physical_key": original.KEY, "original_call_id": CALL_ID, "raw": fp(raw_path),
                  "work_matrix": fp(matrix_path), "independent_D_sha256": FROZEN_SHA,
                  "sources": card["sources"], "independent_archive": card["independent_archive"],
                  "original_source_fingerprints": manifest, "native_counters": counter,
                  "authorization": fp(HERE / "JP本轮授权摘录.md"), "script": fp(Path(__file__)),
                  "original_gate": raw["strict_solver_gate"], "all_work_rows": 11553,
                  "all_variable_bounds": 4321, "round_before": TOTAL, "LP": 0}
    return input_card, card, lp, x, lo, hi, cert, weight, feet, helpers, cp


def once():
    if rows(TAPE) or MARK.exists():
        raise PermissionError("review already started")
    enforce_zero_lp()
    event("start", LP=0)
    try:
        digest = synthetic_check()
        event("synthetic_pass", evidence=digest, LP=0)
        entry, card, lp, x, lo, hi, cert, weight, feet, helpers, cp = bind()
        digest = save("D-P同键回验_入口核验.json", entry)
        event("inputs_pass", evidence=digest, LP=0)
        ident = uuid4().hex
        digest = save(MARK.name, dict(id=ident, original_call_id=CALL_ID, LP=0, max_correction=1,
                                     raw_sha256=RAW_SHA, matrix_sha256=MATRIX_SHA))
        event("static_review_reserve", id=ident, evidence=digest, LP=0)
        prev_dir, prev_tape = original.HERE, original.WORK_LOG
        original.HERE, original.WORK_LOG = HERE, TAPE
        try:
            original.finish_certificate(lp, x, lo, hi, cert, weight, feet, helpers, cp,
                                        CALL_ID, RAW_SHA, card, MATRIX_SHA)
        finally:
            original.HERE, original.WORK_LOG = prev_dir, prev_tape
    except Exception as exc:
        event("stop", reason=f"{type(exc).__name__}: {exc}", LP=0)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(once())
