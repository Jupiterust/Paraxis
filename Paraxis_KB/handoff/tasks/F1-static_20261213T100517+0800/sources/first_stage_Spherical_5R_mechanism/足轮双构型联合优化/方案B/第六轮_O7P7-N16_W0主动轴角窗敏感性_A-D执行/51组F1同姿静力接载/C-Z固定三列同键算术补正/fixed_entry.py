"""Apply the one authorized three-column update and the original complete verifier."""
from collections import Counter
from hashlib import sha256
from math import fsum
from pathlib import Path
from time import perf_counter_ns as tick
import json
import os
import sys

HERE = Path(__file__).resolve().parent
ARCH = HERE.parent
ROOT = ARCH.parent
REPLACEMENT = ARCH / "C-Z法向化简单次替代LP"
DIAG = ARCH / "C-Z零LP校正基诊断"
AUTH = ROOT / "51组F1_C-Z固定三列一次同键算术补正_JP原始授权登记.md"
REVIEW = ROOT / "分析Agent1_C-Z零LP校正基诊断_独立审核意见_v1.0.md"
KEY = "A/F1/+16mm/W0/51"
SLOTS = ("D-Z","C-P","D-P")
COLS = (62,230,1241)
CELLS = (20,76,413)
SIGN = "053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
LOG = HERE / "C-Z固定三列持久流水.jsonl"
PRIOR = REPLACEMENT / "C-Z替代LP持久流水.jsonl"
PRIOR_SHA = "BAB77361A0F4D30331DC07E3752D53095D834C00FD8619D1CB6FEFAF0444F711"
RAW = REPLACEMENT / "C-Z替代_原格序未校正向量.json"
MATRIX = ARCH / "C-Z_LP矩阵与格序.npz"
TASK_AUTH_SHA = "A8C5682BDE32BBA6E395AB8EAE487E3C547322AA6167FC081526FC1804ACACF3"
SOURCE = {
    AUTH: TASK_AUTH_SHA,
    REVIEW: "B5F82085DBE6F591B9912BCCDABB67CE11E187F670702329C9B7C3826F04972C",
    RAW: "85D10109B2A30837F75E877AA0C7FFB3F5AF2A9D7B07998746EFF7616300C420",
    MATRIX: "E2A722EB7F6584DAC5E85E5AFB9C5FFAAD46F32FF16AB92F57B5199F4032E2E7",
    PRIOR: PRIOR_SHA,
    DIAG/"交付指纹.json": "21230C4196E9DCFC9ED934B4F9A13E707C742F17BF273E110CEF715DA67A06FD",
    DIAG/"校正基只读诊断.json": "81F25F32FB627452EAD7F13F96830EE8C57C7A87F0990EE8EC6AD5C696A27392",
    REPLACEMENT/"交付指纹.json": "5D8A19523EB718AE6D3D16E85A461B629B909D435AB625DAB041A0FAE7302575",
}
FILES = ("fixed_entry.py","supervise.py","deliver.py")


def fingerprint(path):
    data = path.read_bytes()
    return {"bytes":len(data),"sha256":sha256(data).hexdigest().upper()}


def check(path, expected):
    rec = fingerprint(path)
    if rec["sha256"] != expected:
        raise ValueError(f"source fingerprint differs: {path}")
    return rec


def read(path):
    return json.loads(path.read_bytes())


def events():
    whole = LOG.read_bytes()
    prefix = PRIOR.read_bytes()
    assert whole.startswith(prefix)
    return list(map(json.loads,whole[len(prefix):].splitlines()))


def ready(mode):
    env = os.environ
    assert (env.get("P"),env.get("S"))==("C","51") and env["FIXED_MODE"]==mode
    assert tick()<int(env["LIMIT_NS"])
    start, = [r for r in events() if r["event"]=="pack_start" and r["run"]==env["R"]]
    assert start["signed"]==SIGN and start["worker"] in ("fixed_entry.py","deliver.py")


def append(event, **data):
    env = os.environ
    row = dict(event=event, pack=env["P"], sub=env["S"], run=env["R"], signed=SIGN, at_ns=tick(), **data)
    with LOG.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert events()[-1]==row


def save(name,payload):
    path = HERE / name
    temporary = path.with_suffix(path.suffix+".writing")
    assert not path.exists()
    with temporary.open("x",encoding="utf8",newline="\n") as f:
        json.dump(payload,f,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.tolist())
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(path)
    return fingerprint(path)["sha256"]


def binding():
    sources = {str(p):check(p,h) for p,h in SOURCE.items()}
    for folder in (DIAG, REPLACEMENT):
        for n,v in read(folder/"交付指纹.json").items():
            p = folder/n
            found = check(p,v["sha256"])
            assert found==v
            sources[str(p)]=found
    diag = read(DIAG/"校正基只读诊断.json")
    old = read(REPLACEMENT/"C-Z替代_计量账.json")
    raw = read(RAW)
    assert old["cumulative"]==12525 and not old["passed"] and old["lps"]==1
    assert diag["physical_key"]==raw["physical_key"]==KEY
    assert diag["solve_id"]==raw["solve_id"]==old["replacement_reservation"]["id"]
    assert tuple(diag["basis_diagnostic_only"]["columns"])==COLS and diag["actual_correction"]==diag["new_LP"]==0
    sys.path.insert(0,str(REPLACEMENT))
    from entry import bind
    # Only the predecessor's read-only binder is called. It verifies the archived physical
    # pose, original matrix and all port-model dependencies without dispatching its solver.
    physical, _, lp, problem, cert, normal, weight, feet, helpers = bind()
    assert physical["physical_key"]==KEY and physical["original_matrix_sha256"]==SOURCE[MATRIX]
    import numpy as np
    x = np.asarray(raw["full_4321"],dtype=float)
    x.flags.writeable = False
    lo = np.asarray([-np.inf if a is None else a for a,b in lp["bounds"]])
    hi = np.asarray([np.inf if b is None else b for a,b in lp["bounds"]])
    normal.original_check(lp,x,(lo,hi))
    assert np.all(lp["active"][list(CELLS)])
    assert np.all(x[list(COLS)]>lo[list(COLS)]) and np.all(x[list(COLS)]<hi[list(COLS)])
    assert np.array_equal(x,problem.embed(x[problem.columns]))
    assert bool(np.all(lp["Aeq"][np.ix_([0,1,5],COLS)]==0.))
    card = dict(sources=sources, frozen_physical_binding=physical, source_solve_id=raw["solve_id"],
                physical_key=KEY, fixed_columns=list(COLS), fixed_cells=list(CELLS),
                files={k:fingerprint(HERE/k) for k in FILES})
    return card, diag, x, lo, hi, lp, cert, normal, weight, feet, helpers


def banded_correction(lp,x,cert,diag):
    import numpy as np
    rows = np.array([2,3,4])
    cols = np.array(COLS)
    full_A = lp["Aeq"]
    full_b = lp["b"]
    M = full_A[np.ix_(rows,cols)]
    eps = np.finfo(float).eps
    # One fixed-size factorization. No alternative basis and no second correction.
    inverse = np.linalg.solve(M,np.eye(3))
    before = full_b-cert.longdot(full_A,x)
    step = inverse@before[rows]
    out = x.copy()
    out[cols] += step
    after = full_b-cert.longdot(full_A,out)
    diff = out[cols]-x[cols]
    changed = np.flatnonzero(out.view(np.uint64)!=x.view(np.uint64))
    assert not np.setdiff1d(changed,cols).size
    assert np.all(after[[0,1,5]]==0.)
    da = 2*cert.POINT_ROUND_M
    b_components = dict(
        remaining_nominal_residual=abs(after[rows]),
        mass_and_first_moment_source=np.array([4e-13,9.81*cert.MASS_FIRST_ROUND_KGM,9.81*cert.MASS_FIRST_ROUND_KGM]),
        material_point_source=np.r_[0.,np.repeat(da*fsum(abs(out[:-1])),2)],
        dot_roundoff=64*eps*(abs(full_A[rows])@abs(out)))
    rho = sum(b_components.values())
    defect = abs(np.eye(3)-inverse@M) + 32*eps*(abs(inverse)@abs(M)+np.eye(3))
    da_basis = np.broadcast_to(np.array([0.,da,da])[:,None],M.shape)
    eta = float(np.linalg.norm(defect+abs(inverse)@da_basis,np.inf))
    assert eta<1.e-7
    g = abs(inverse)@rho
    inverse_remainder = (eta/(1.-eta))*max(g)
    force_err = g+inverse_remainder
    update_rounding = 32*eps*(abs(out[cols])+abs(step)+force_err)
    force_err += update_rounding
    interval = np.zeros_like(out)
    interval[cols] = force_err
    projected_guard_snapshot = np.asarray(diag["basis_diagnostic_only"]["total_work_bound_guard_N"])
    assert np.all(abs(diff)+force_err<=projected_guard_snapshot)
    details = dict(one_correction=True, dimension=3, columns=list(COLS), changed_columns=changed,
        cells=list(CELLS), independent_rows=["Fz","Mx","My"], structurally_zero_rows=["Fx","Fy","Mz"],
        raw_values_N=x[cols], signed_unrounded_step_N=step, stored_delta_N=diff, corrected_values_N=out[cols],
        raw_residual_6=before, corrected_residual_6=after, eq_matrix=M, basis_inverse=inverse,
        perturbation_norm_infinity=eta, source_rhs_components=b_components, source_and_roundoff_rhs_bound=rho,
        correction_component_bound_N=force_err,
        inverse_component_contributions_N={k:abs(inverse)@v for k,v in b_components.items()},
        inverse_remainder_bound_N=inverse_remainder, update_rounding_bound_N=update_rounding)
    return out, interval, details


def run():
    ready("execute")
    assert os.environ["FIXED_AUTH"]==TASK_AUTH_SHA
    assert not any(r["event"]=="fixed_correction_reserve" for r in events())
    card,diag,x,lo,hi,lp,cert,normal,weight,feet,helpers = binding()
    approved, = [e for e in events() if e["event"]=="fixed_correction_preflight"]
    assert approved["evidence"]==fingerprint(HERE/"C-Z固定三列_入口核验.json")["sha256"]
    assert card==read(HERE/"C-Z固定三列_入口核验.json")
    from uuid import uuid4
    ident = uuid4().hex
    append("fixed_correction_reserve",id=ident,key=KEY,authorized_columns=list(COLS),
           authorization=TASK_AUTH_SHA,original_vector_sha256=SOURCE[RAW],matrix_sha256=SOURCE[MATRIX],new_LP=0)
    try:
        out,interval,correction = banded_correction(lp,x,cert,diag)
        witness = save("C-Z固定三列_补正向量与误差分项.json",dict(physical_key=KEY,correct_id=ident,
             archive_candidate_solve_id=card["source_solve_id"], original_vector_sha256=SOURCE[RAW],
             original_matrix_sha256=SOURCE[MATRIX],full_corrected_4321=out,
             component_error_bound_4321=interval,correction=correction))
        append("fixed_correction_vector_saved",id=ident,evidence=witness)
        verify(ident,witness,card,lp,x,out,interval,correction,lo,hi,cert,normal,weight,feet,helpers)
    except BaseException as error:
        append("fixed_correction_stop",id=ident,error=f"{type(error).__name__}: {error}")
        raise


def verify(ident,witness,card,lp,x,out,interval,correction,lo,hi,cert,normal,weight,feet,helpers):
    import numpy as np
    # Feed the stored one-shot result into the original contact and port verifiers.
    # This callback does not perform any arithmetic update.
    result = cert.certify_contacts(lp,x,weight,correction_fn=lambda *args:(out[:-1],interval[:-1],correction))
    original_residual = normal.original_check(lp,out,(lo,hi),pre=False)
    A = lp["Aub"]
    eps = 32*np.finfo(float).eps
    row_guard = abs(A)@interval+eps*(abs(A)@abs(out)+abs(lp["bub"]))
    row_excess = A@out-lp["bub"]+row_guard
    edge_guard = interval+eps*abs(out)
    fixed = (lo==0.) & (hi==0.)
    edge_guard[fixed] = 0.
    edges = np.vstack((lo-out+edge_guard,out-hi+edge_guard))
    max_row = float(max(0.,np.max(row_excess)))
    max_edge = float(max(0.,np.max(edges)))
    if max(max_row,max_edge)>1.e-7:
        result["issues"].append("conservative original work row or variable bound overflow")
    assert np.all(out[fixed]==0.) and np.all(interval[fixed]==0.)
    result = cert.certify_ports(lp,result,weight,feet,helpers)
    assert np.array_equal(result["foot_grid_force_N"].ravel().view(np.uint64),out[:-1].view(np.uint64))
    worst_edge, worst_column = np.unravel_index(np.argmax(edges),edges.shape)
    result.update(physical_key=KEY,correct_id=ident,vector_sha256=witness,passed=not result["issues"],
        original_equilibrium_residual=original_residual,work_row_count=len(row_excess),original_variable_count=len(x),
        max_original_row_excess=max_row,worst_original_row_0=int(np.argmax(row_excess)),
        max_original_variable_excess=max_edge,worst_variable_0=int(worst_column),
        worst_variable_edge=("lower","upper")[worst_edge],strict_zero_variable_count=int(sum(fixed)),
        fixed_nonbasis_count=len(x)-len(COLS),old_replacement_pass=False,new_LP=0,round_total=12525,
        wheel_gap_lower_m=card["frozen_physical_binding"]["wheel_gap_lower_m"])
    evidence=save("C-Z固定三列_完整格力与承力验收.json",result)
    append("fixed_correction_verdict",id=ident,evidence=evidence,passed=result["passed"])
    print("C-Z strict acceptance:",result["passed"],"max work row/variable excess:",max_row,max_edge)
    print("Notes:",result["issues"])
    if not result["passed"]:
        raise ValueError("strict check did not pass")


def preflight():
    ready("preflight")
    assert not os.environ.get("FIXED_AUTH")
    assert not any(r["event"]=="fixed_correction_reserve" for r in events())
    card, *_ = binding()
    proof = save("C-Z固定三列_入口核验.json",card)
    append("fixed_correction_preflight",evidence=proof,key=KEY,new_LP=0)
    print("Preflight accepted",proof)


if __name__=="__main__":
    mode, = sys.argv[1:]
    if mode == "preflight":
        preflight()
    elif mode == "execute":
        run()
    else:
        raise PermissionError("this worker supports one fixed arithmetic correction only")