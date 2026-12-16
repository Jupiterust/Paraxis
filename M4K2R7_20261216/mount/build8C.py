from p8 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2
def cone(h):
 ax=gp_Ax2(g.gp_Pnt(53,-10.5,0),g.gp_Dir(0,1,0))
 return g.union(BRepPrimAPI_MakeCone(ax,4+h,4+h+.4,1.5).Shape(),bolt(4.4+h,P,-9,-4.5))
arr=get('P8B.step')
s=arr[0];b=arr[1];source=readmotor()[2]
t=cut(cone(0),bolt(2.9,P,-11,-4))
for j in range(6):
 c=g.tx(t,turn(j))
 print('boundary',j,vol(c)-V(share(c,source)),flush=True)
 s=g.union(s,c);b=cut(b,g.tx(cone(.10),turn(j)))
 print(j,valid(s),valid(b),flush=True)
if valid(s)[:2]==(1,True)and valid(b)[:2]==(1,True):
 q=export('P8C.step',[s,b,*arr[2:]])
 tab('P8C.csv',[dict(i=i,name=('root' if i==0 else 'PA' if i==1 else 'nut' if i%2==0 else 'screw'),volume=vol(r),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(r)*d/1000)for i,r in enumerate(q)])
 print('massDelta',.0027*(vol(s)-vol(arr[0]))+.0014*(vol(b)-vol(arr[1])))


