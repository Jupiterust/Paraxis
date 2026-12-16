from datum import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
for fp,base,y,r,ph in [('frame.step',get('plate/plate5.step')[0],-42.6,42,0),('direct.step',readmotor()[1],-40.1,50,30)]:
 t=get(fp)
 p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 def overlap(a,b):
  z=g.BRepAlgoAPI_Common(a,b);assert z.IsDone();return z.Shape()
 def area(a):
  z=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(a,z,1e-8);return z.Mass()
 face=overlap(overlap(t[0],p),overlap(base,p));print(fp,area(face),flush=True)
 for i,de in enumerate(range(ph,ph+360,60)):
  x,z=r*math.cos(math.radians(de)),r*math.sin(math.radians(de))
  a=overlap(face,bolt(3.4,[x,0,z],y-1,y+1))
  print(de,area(a),area(a)/(math.pi*(3.4**2-1.7**2)),flush=True)

