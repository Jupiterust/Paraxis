"""Primitive fixed linear model wrapper; no extra solver invocations."""
from ledger import *
import sys
from scipy.optimize import linprog
import numpy as np
if __name__=='__main__':
    src=load(Path(sys.argv[1])); ret=linprog(src['c'],A_ub=src['A'],b_ub=src['b'],A_eq=src['E'] or None,
                b_eq=src['f'] or None,bounds=src['bounds'],method=src['method'],
                options=dict(maxiter=500,time_limit=24.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,ipm_optimality_tolerance=1e-10))
    d=dict(status=ret.status,success=bool(ret.success),message=ret.message,nit=ret.nit,
           crossover_nit=getattr(ret,'crossover_nit',None))
    if ret.x is not None:
        d.update(x=ret.x.tolist(),fun=float(ret.fun),eq_marg=ret.eqlin.marginals.tolist(),
          ineq_marg=ret.ineqlin.marginals.tolist(),lower_marg=ret.lower.marginals.tolist(),upper_marg=ret.upper.marginals.tolist())
    save(sys.argv[2],d)
