from base7 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def area(a):
 g1=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(a,g1,1e-8);return g1.Mass()
def plane(v,s,y):
 pl=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 return area(share(share(s,pl),share(v,pl)))

u=readmotor();arr=get('P7A.step')
for i,q in enumerate(arr[14:]):
 print(i,vol(q)-V(share(q,u[2])),plane(arr[0],q,-4.5),plane(u[1],q,-32.1),flush=True)
for v,dy,y in [(arr[0],.12,-7.5),(arr[0],.12,-4.5),(u[1],-.12,-32.1)]:
 b=g.tx(arr[1],xf(np.eye(3),[0,dy,0]))
 print('stop',dy,plane(v,b,y),V(share(b,v)),flush=True)

