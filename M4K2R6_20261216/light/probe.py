from base7 import *
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
a=readmotor()[2];b=BRepClass3d_SolidClassifier(a)
for y in [-.1,-1.99,-2.01,-4.05,-4.6,-5.85,-7.5,-8.55,-10,-12,-14,-19,-22,-26,-29,-32]:
 for z in (0,3,4.5,5.5):
  status=None;L=[]
  for i in range(260,595):
   b.Perform(g.gp_Pnt(i*.1,y,z),.0001)
   v=b.State() in [g.TopAbs_IN,g.TopAbs_ON]
   if v!=status:L.append((i*.1,v));status=v
  print(y,z,L)
  
