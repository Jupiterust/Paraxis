from shop9 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2
a=get('P9E.step')
s=a[0]
# stepped cutter orbit, radii 5.65, tip R1.25, neck R1.2, shank R1.55
rows=[]
for j in range(6):
 for r,y0,y1 in [(1.25,-7.7,-4.5),(1.20,-10.7,-7.7),(1.55,-34.5,-10.7),(7.,-48.,-34.5)]:
  shell=bolt(5.65+r,P,y0,y1)
  if r<5.65:shell=cut(shell,bolt(5.65-r,P,y0-.1,y1+.1))
  w=V(share(g.tx(shell,turn(j)),s))
  print('step',j,r,w,flush=True)
  rows.append(dict(j=j,r=r,y0=y0,y1=y1,hit=w))
 for d in [4.6,5.8,7.5]:
  sh=bolt(d/2,P,-2.1 if d==7.5 else -32.1,.05)
  print('front',j,d,V(share(g.tx(sh,turn(j)),s)),flush=True)
 k=bolt(3.5,P,-.08,5)
 for h in [-2.3,2.3]:k=g.union(k,bolt(.5,[53,0,h],-1.38,1))
 k=g.tx(k,turn(j))
 print('driver',j,V(share(k,a[0])),V(share(k,a[2+j*2])),flush=True)
 ax=gp_Ax2(g.gp_Pnt(53,-10.5,0),g.gp_Dir(0,1,0))
 f=get('shell9F.step')[0]
 ann=cut(*[BRepPrimAPI_MakeCone(ax,r,r+.4,1.5).Shape()for r in [4.6,4.2]])
 d=g.tx(ann,turn(j))
 print('cone',j,vol(d)-V(share(d,f)),flush=True)
tab('reach.csv',rows)

