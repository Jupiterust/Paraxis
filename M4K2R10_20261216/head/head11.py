from core10 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.TopoDS import TopoDS
from math import sin,cos,pi,sqrt
k10=k9.parent/'M4K2R9_20261216';P=[53,0,0]
def hx(af,lo,hi,offset=0):
 poly=BRepBuilderAPI_MakePolygon()
 for j in range(6):
  t=j*pi/3+offset*pi/180
  poly.Add(g.gp_Pnt(53+af/sqrt(3)*cos(t),lo,af/sqrt(3)*sin(t)))
 poly.Close()
 return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(poly.Wire()).Face(),gp_Vec(0,hi-lo,0)).Shape()
def move(v,j):
 t=j*pi/3
 return g.tx(v,xf(np.array([[cos(t),0,-sin(t)],[0,1,0],[sin(t),0,cos(t)]])))
def screw(offset=0):
 sh=g.union(bolt(2.90,P,-39.9,-37.1),bolt(1.50,P,-37.1,-3.1))
 fil=BRepFilletAPI_MakeFillet(sh);e1=[]
 for e in g.walk(sh,g.TopAbs_EDGE):
  x,y,z,a,b,c=g.box(e)
  if abs(y+37.1)+abs(b+37.1)+abs(x-51.5)+abs(a-54.5)<.001:e1.append(e)
 assert len(e1)==2
 fil.Add(.12,TopoDS.Edge(e1[0]));fil.Build();assert fil.IsDone()
 return g.cut(fil.Shape(),hx(2.5,-40.2,-38.45,offset))
def sample():
 check(k10/'SHA256.txt','294A1DC3B993ED4E397FD576630A6D13F6B7C3D65E78ABA2C788897F425A2FC1')
 return get(k10/'serviceB.step')
if __name__=='__main__':
 a=sample()
 b=screw()
 print('mass',vol(b)*.00785,'delta',6*(vol(b)-vol(a[3]))*.00785)
 for j in range(6):
  a[3+2*j]=move(b,j)
 u=savepart(g.compound(a),'Head11.step')
 assert len(u)==22 and max(abs(vol(t)-vol(v))for t,v in zip(u,a))<1e-5
 print('ok')

