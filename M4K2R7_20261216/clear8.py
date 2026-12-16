from common8 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2
p=parts8();q=p[1]
plate=get('plate8.step')[0]
def cone(y,h,r1,r2):
 return BRepPrimAPI_MakeCone(gp_Ax2(g.gp_Pnt(53,y,0),g.gp_Dir(0,1,0)),r1,r2,h).Shape()
a=g.union(cone(-10.5,1.5,4.2,4.6),bolt(4.6,[53,0,0],-9,-4.5))
a=g.union(a,bolt(4.2,[53,0,0],-32.2,-10.5))
for j in range(6):
 phi=math.radians(60*j);c=math.cos(phi);s=math.sin(phi)
 t=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
 q=g.cut(q,g.tx(a,t))
 assert valid(q)[:2]==(1,True)
print('mass delta',.0014*(vol(q)-vol(p[1])),flush=True)
r=savepart(q,'shell8R.step')[0]
for dy in [0,.05,.10,.15,.2,.5,1,2,3,6,12,20,30,35]:
 print('withdraw',dy,common6(r,g.tx(p[0],xf(np.eye(3),[0,dy,0]))),common6(r,g.tx(plate,xf(np.eye(3),[0,-dy,0]))),flush=True)
