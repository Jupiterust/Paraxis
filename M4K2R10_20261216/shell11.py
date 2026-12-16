from prep11 import *
from math import pi,cos,sin
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def move(j,v):
 p=j*pi/3;c=cos(p);s=sin(p)
 return g.tx(v,xf(np.array([[c,0,-s],[0,1,0],[s,0,c]])))
def com(a,b):
 x=g.BRepAlgoAPI_Common(a,b);assert x.IsDone();return x.Shape()
def area(v):
 p=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(v,p,1e-8);return p.Mass()
def station(q,y):
 p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-75.,75.,-75.,75.).Face()
 return com(q,p)
if __name__=='__main__':
 a=get('head/Head11.step')
 s=a[1]
 A=g.block(46,-32.2,-2.6,7,21.1,5.2)
 B=g.block(53,-10.75,-5.6,8,6.2,11.2)
 for j in range(6):
  for v in [A,B]:
   s=g.cut(s,move(j,v));print(j,valid(s)[:2],vol(s),flush=True)
   assert valid(s)[:2]==(1,True)
 u=savepart(s,'Shell11.step')[0]
 print('delta',.0014*(vol(u)-vol(a[1])),flush=True)
 rows=[]
 for label,item in [('K10',a[1]),('vent',u)]:
  for part,shift,st in [(0,.12,-7.5),(0,.12,-4.5),(14,-.12,-32.1)]:
   f=g.tx(item,xf(np.eye(3),[0,shift,0]))
   w=area(com(station(f,st),station(a[part],st)))
   rows.append(dict(label=label,y=st,area=w,clash=common6(f,a[part])))
   print(rows[-1],flush=True)
 out10('stops.csv',rows)
 for i,v in enumerate(a):
  if i!=1:assert common6(u,v)<1e-6
 print('OK')

