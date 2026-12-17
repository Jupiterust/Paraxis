from hook9 import *
from math import radians
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
qs=get('J9H.step');rot=[]
for deg in [0,.5,1.,1.1,1.2,1.3,1.4]:
 for dr in [0.,.05,.07,.08,.09,.10]:
  q=g.tx(qs[2],xf(Rotation.from_rotvec([0,0,radians(deg)]).as_matrix(),[dr,0.,0.]))
  rot.append(dict(deg=deg,radial=dr,V=common6(q,qs[0])))
out10('rotH.csv',rot)
for q in rot:
 if q['V']>0:print(q)


