import json,sys
from pathlib import Path
from scipy.optimize import linprog
from meter import write
p=Path(sys.argv[1]);d=json.loads(p.read_text('utf8'))
v=linprog(d['c'],A_ub=d['A'],b_ub=d['b'],A_eq=d['E'],b_eq=d['f'],bounds=(None,None),
          method=d['method'],options=dict(maxiter=500,time_limit=24.,primal_feasibility_tolerance=1e-10,
                 dual_feasibility_tolerance=1e-10,ipm_optimality_tolerance=1e-10))
x=dict(status=v.status,success=bool(v.success),nit=v.nit,message=v.message,
        crossover_nit=getattr(v,'crossover_nit',None))
if v.success:
    x.update(x=v.x.tolist(),objective=v.fun,eq=v.eqlin.marginals.tolist(),ub=v.ineqlin.marginals.tolist())
write(sys.argv[2],x)
