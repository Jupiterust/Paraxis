from base7 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
s=readmotor()[2]
for r in [36,37,38,40,43,45]:
 q=share(s,g.block(r,-8.5,-18,.1,10,36))
 print(r,[(g.box(t),vol(t)) for t in g.walk(q,g.TopAbs_SOLID)],flush=True)

