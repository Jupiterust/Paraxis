"""Synthetic-only HiGHS control checks. No project matrices are accepted."""
from hashlib import sha256
from pathlib import Path
from time import perf_counter_ns
import inspect
import json
import sys
import warnings

import numpy as np
import scipy
from scipy import sparse
from scipy.optimize import linprog, OptimizeWarning
from scipy.optimize import _linprog_highs
from scipy.optimize._highspy import _core, _highs_wrapper

HERE=Path(__file__).resolve().parent
BASELINE={"maxiter":500,"time_limit":25.0,"presolve":False,
          "primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9,
          "ipm_optimality_tolerance":1e-9}


def snap(p):
    b=p.read_bytes()
    return dict(path=str(p),bytes=len(b),sha256=sha256(b).hexdigest().upper())


def model():
    # Independent, exactly feasible synthetic block. x = 1/2 in every column
    # is feasible and every feasible point is optimal because the objective is zero.
    A=np.random.default_rng(90120).integers(-5,6,size=(8,16)).astype(float)
    b=A@np.full(16,.5)
    repetition=128
    return A,b,sparse.kron(sparse.eye(repetition,format="csr"),A,format="csr"),np.tile(b,repetition)


def synthetic(name,A,b,patch):
    opts=dict(BASELINE,**patch,disp=True)
    print("BEGIN NATIVE FIXTURE",name,flush=True)
    t=perf_counter_ns()
    with warnings.catch_warnings(record=True) as warnings_list:
        warnings.simplefilter("always",OptimizeWarning)
        result=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=b,bounds=(0,1),method="highs-ipm",options=opts)
    print("END NATIVE FIXTURE",name,"status",result.status,"ipm",result.nit,"crossover",result.crossover_nit,flush=True)
    return dict(case=name,options=opts,ipm=int(result.nit),crossover=int(result.crossover_nit),
                status=int(result.status),success=bool(result.success),message=result.message,
                elapsed_s=(perf_counter_ns()-t)/1e9,
                max_equality_residual=None if result.x is None else float(max(abs(A@result.x-b))),
                min_box_slack=None if result.x is None else float(min(min(result.x),min(1.-result.x))),
                objective=None if result.fun is None else float(result.fun),
                scipy_optimize_warnings=[str(x.message) for x in warnings_list])


def main():
    A,b,M,target=model()
    h=_core._Highs()
    h.setOptionValue("output_flag",False)
    options=dict()
    for k in ("run_crossover","ipm_iteration_limit","simplex_iteration_limit","simplex_update_limit",
              "time_limit","crossover_iteration_limit","crossover_update_limit","crossover_maxiter","ipx_crossover_iteration_limit"):
        status,val=h.getOptionValue(k)
        options[k]=dict(status=str(status),val=val if not isinstance(val,float) or np.isfinite(val) else str(val))
    assert options["run_crossover"]["val"]=="on"
    assert h.setOptionValue("run_crossover","off")==_core.HighsStatus.kOk
    off_status,off_value=h.getOptionValue("run_crossover")
    assert off_status==_core.HighsStatus.kOk and off_value=="off"
    assert h.getOptionType("crossover_iteration_limit")[0]==_core.HighsStatus.kError

    stress=synthetic("native_500_maxiter_crossover_on",M,target,{"run_crossover":"on"})
    nonexistent=synthetic("native_unrecognized_crossover_limit_500",M,target,
                          {"run_crossover":"on","crossover_iteration_limit":500})
    off=synthetic("native_crossover_off",M,target,{"run_crossover":"off"})
    off_default=synthetic("native_crossover_off_default_presolve",M,target,{"run_crossover":"off","presolve":True})
    capped=synthetic("native_ipm_iter_zero",M,target,{"run_crossover":"off","maxiter":0})
    timed=synthetic("native_solver_time_zero",M,target,{"run_crossover":"off","time_limit":0.})
    assert stress["success"] and stress["ipm"]<=500 and stress["crossover"]>500
    assert nonexistent["crossover"]==stress["crossover"]
    assert any("Ignoring options" in s and "crossover_iteration_limit" in s or
               "Unrecognized options detected" in s and "crossover_iteration_limit" in s
               for s in nonexistent["scipy_optimize_warnings"])
    assert off["success"] and off["crossover"]==0 and off["max_equality_residual"]<=1e-9
    assert off_default["success"] and off_default["crossover"]==0
    assert capped["status"]==1 and "iteration limit" in capped["message"].lower()
    # On this version a zero internal timer can return optimal. The outer watchdog is tested separately.

    try:
        linprog(np.array([1.]),method="highs-ipm",callback=lambda r: None)
    except NotImplementedError as e:
        disabled=str(e)
    else:
        raise AssertionError("public linprog unexpectedly accepted a callback")
    payload=dict(scope="synthetic only; no project vector or matrix read",project_LP=0,
        runtime=dict(python=sys.version,scipy=scipy.__version__,numpy=np.__version__,highs=h.version(),
            scipy_linprog_ipm_source=snap(Path(inspect.getfile(_linprog_highs))),
            scipy_highs_wrapper=snap(Path(inspect.getfile(_highs_wrapper))),
            native_core=snap(Path(_core.__file__)),
            python_highspy_callback_export=sorted(k for k in dir(_core) if "callback" in k.lower())),
        native_options=options,precall_off_readback=off_value,public_callback_rejection=disabled,
        prototype_A=A.tolist(),prototype_b=b.tolist(),block_repetition=128,case_count=6,
        tests=[stress,nonexistent,off,off_default,capped,timed],native_positive_crossover_hard_limit_proven=False,
        native_off_verified=True)
    with (HERE/"原生HiGHS合成结果.json").open("x",encoding="utf8",newline="\n") as f:
        json.dump(payload,f,indent=2,ensure_ascii=False,allow_nan=False)
        f.write("\n")
    print([(v["case"],v["status"],v["ipm"],v["crossover"]) for v in payload["tests"]])


if __name__=="__main__":
    main()