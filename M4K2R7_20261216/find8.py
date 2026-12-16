from common8 import *
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
arr=get('mount/P8B.step');plate=get('mount/plate8B.step')[0]
def mat(v):
 b=BRepClass3d_SolidClassifier(v)
 def chk(r,y,z):
  b.Perform(g.gp_Pnt(float(r),float(y),float(z)),.00001)
  return b.State()==g.TopAbs_IN
 return chk
a,b=mat(arr[1]),mat(plate)
for i in range(0,60):
 t=np.deg2rad(i)
 rs=[r for r in np.arange(39,55,.2) if all(ch(r*math.cos(t),y,r*math.sin(t)) for ch,y in [(a,-31.95),(a,-30),(a,-29.4),(b,-32.25),(b,-33.5)])]
 if rs:print(i,round(min(rs),2),round(max(rs),2),len(rs))
