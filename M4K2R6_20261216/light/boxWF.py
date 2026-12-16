from base7 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def section(s,j,r):
 t=g.tx(s,turn(-j))
 p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(r,0,0),g.gp_Dir(1,0,0)),-18,18,-18,18).Face()
 q=share(p,t)
 # restrict to local beam
 q=share(q,g.block(34,-10,-17.52,25,12,35.04))
 b=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(q,b,1e-8);A=b.Mass()
 if A<1e-6:raise ValueError
 x,y,z=b.CentreOfMass().Coord()
 I=b.MatrixOfInertia()
 return g.box(q),A,y,z,I.Value(2,2),I.Value(3,3),I.Value(2,3),len(list(g.walk(q,g.TopAbs_FACE)))
for file in ['P7W']:
 s=get(file+'.step')[0];o=[]
 for j in range(6):
  for r in [36.1,36.5,36.8,37,37.3,37.6,38,39,40,41,42,43,44,45,45.99,46.01,47,48,49,50,51,52,53]:
   bb,A,y,z,Iy,Iz,Iyz,n=section(s,j,r)
   o.append(dict(j=j,r=r,A=A,y=y,z=z,yl=bb[1],yh=bb[4],zl=bb[2],zh=bb[5],Iy=Iy,Iz=Iz,Iyz=Iyz,n=n))
  print(file,j,min((v['A'],v['r'])for v in o if v['j']==j),flush=True)
 tab(file+'finebox.csv',o)




