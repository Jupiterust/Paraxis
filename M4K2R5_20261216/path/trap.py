from path6 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def area(a):
 g1=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(a,g1,1e-8);return g1.Mass()
alu,poly=get('P6F.step')[:2]
m=readmotor()[1];full=assembly()
for v in [40,59,60,42,95]:
 print('dist',v,g.dist(poly,full[v]),g.dist(alu,full[v]),flush=True)
for x,y in [(40,42),(40,60),(40,59),(59,60),(59,61),(0,59)]:
 print('d',x,y,g.dist(full[x],full[y]),flush=True)
for k,dy,v,y in [('front',.2,alu,-8.5),('rear',-.5,m,-32.1),('rear95',-.5,full[95],-32.1),('mount',0,m,-32.1)]:
 s=g.tx(poly,xf(np.eye(3),[0,dy,0]))if k!='mount' else alu
 pl=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 a=share(share(s,pl),share(v,pl))
 print(k,area(a),V(share(s,v)),flush=True)
 if k=='mount':
  for j in range(6):print('ear',j,area(share(a,g.tx(bolt(7,[53,0,0],-33,-32),turn(j)))),flush=True)

