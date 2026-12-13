from pathlib import Path
import sys,json
sys.path[:0]=[str(Path(__file__).resolve().parent),str(Path(__file__).resolve().parent.parent/'F0F1_resume04'/'lib')]
from yaw_gate import yaw_lift_ok,A
from flint import ctx
ctx.prec=192
pi=A.pi()
cases=[(pi,A('.05'),False,True),(-pi,A('.05'),False,True),(A(0),A('.05'),True,True),
       (A('.70'),A('.06'),True,False),(A('.77'),A('.03'),False,False),
       (2*pi-A('.70'),A('.01'),False,False),(2*pi-A('.90'),A('.02'),False,True),
       (A('.75'),A(0),False,False),(A('.75'),A(0),True,False),
       (pi+A(0,.02),A('.20'),False,True),(pi,A('.02'),True,False),
       (A('-.2'),A('.01'),False,False)]
for x,d,k,w in cases:
 assert bool(yaw_lift_ok(x,d,k))==w
print(json.dumps(dict(synthetic=len(cases),precision=ctx.prec,passed=True)))
