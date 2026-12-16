from shop10 import *
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.TopAbs import TopAbs_IN,TopAbs_ON
shape=get('P10A.step')[1]
cl=BRepClass3d_SolidClassifier(shape)
def inside(x,y,z):
 cl.Perform(g.gp_Pnt(x,y,z),1e-7)
 return cl.State()in [TopAbs_IN,TopAbs_ON]
rows=[]
for j in range(6):
 p=j*pi/3
 for y in [-31.25,-30,-25,-20,-15,-12,-11,-10.5,-9,-6]:
  r0=4.2 if y<=-10.5 else 4.6
  hits=[]
  for k in range(-180,180,2):
   h=p+k*pi/180;R=r0+.6
   if not inside(53*math.cos(p)+R*math.cos(h),y,53*math.sin(p)+R*math.sin(h)):
    hits.append(k)
  if hits:print(j,y,len(hits),min(hits),max(hits),flush=True)
  rows.append(dict(j=j,y=y,n=len(hits),angles=' '.join(map(str,hits))))
tab('shellcheck.csv',rows)

