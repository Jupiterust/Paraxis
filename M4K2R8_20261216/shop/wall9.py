from shop9 import *
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2
a=get("P9E.step")[1]
b=get(k8/"shell8.step")[0]
rows=[]
for tag,q,R in [('R',a,4.2),('C',b,4.1)]:
 for y0,y1,r0,r1 in [(-31.98,-31.9,R,R),(-31.9,-31.5,R,R),(-31.5,-12,R,R),(-12,-10.5,R,R),(-10.5,-9,R,R+.4),(-9,-4.62,R+.4,R+.4)]:
  def bit(w):
   if r0==r1:return bolt(r0+w,P,y0,y1)
   return BRepPrimAPI_MakeCone(gp_Ax2(g.gp_Pnt(53,y0,0),g.gp_Dir(0,1,0)),r0+w,r1+w,y1-y0).Shape()
  inner=bit(0)
  for w in [.05,.1,.15,.2,.25,.3,.4,.5]:
   ring=cut(bit(w),inner)
   err=vol(ring)-V(share(ring,q))
   print(tag,y0,y1,w,err,flush=True)
   rows.append(dict(tag=tag,y0=y0,y1=y1,w=w,unfilled=err))
   if err>1e-7:break
tab('walls.csv',rows)

