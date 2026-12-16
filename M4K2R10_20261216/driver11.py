from merge11 import *
from math import cos,sin,pi
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
u=get('head/Head11.step')
assert len(u)==22
r=[]
for j in range(6):
 a=j*pi/3
 x=53*cos(a);z=53*sin(a)
 w=BRepBuilderAPI_MakePolygon()
 for l in range(6):
  q=l*pi/3;rr=2.4/3**.5
  w.Add(g.gp_Pnt(x+rr*cos(q),-40.00,z+rr*sin(q)))
 w.Close()
 h=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(),gp_Vec(0,1.45,0)).Shape()
 stud=bolt(1.60,[x,0,z],-65,-40.00)
 tool=g.union(stud,h)
 assert valid(tool)[:2]==(1,True)
 for i,t in enumerate(u):
  d=g.dist(tool,t)
  r.append(dict(j=j,i=i,d=d))
  assert d>.04999,(j,i,d)
 print(j,min(x['d'] for x in r if x['j']==j),r[-7],flush=True)
out10('driver.csv',r)

