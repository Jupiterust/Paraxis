from shop10 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def section(s,r):
 p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(r,0,0),g.gp_Dir(1,0,0)),-18,18,-18,18).Face()
 q=share(share(p,s),g.block(34,-10,-17.52,25,12,35.04))
 b=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(q,b,1e-8)
 A=b.Mass();x,y,z=b.CentreOfMass().Coord();I=b.MatrixOfInertia()
 bb=g.box(q)
 return dict(A=A,y=y,z=z,yl=bb[1],yh=bb[4],zl=bb[2],zh=bb[5],Iy=I.Value(2,2),Iz=I.Value(3,3),Iyz=I.Value(2,3),n=len(list(g.walk(q,g.TopAbs_FACE))))
out=[]
for name,path in [('P9',k9/'shop/P9E.step'),('A','P10A.step'),('B','head10B.step')]:
 s=get(path)[0]
 for j in range(6):
  t=g.tx(s,turn(-j))
  for x in ([37.5,44.45,44.51,44.6,44.7,44.8,44.9,45.0,45.1,45.2,45.3,45.4,45.49,45.51,45.55,45.60,45.65,45.70,45.75,45.80,45.85,45.90,45.95,45.99,46.01]if j<2 else [37.5,45.99,46.01]):
   out.append(dict(name=name,j=j,r=x,**section(t,x)))
  print(name,j,out[-2],flush=True)
tab('slices.csv',out)

