from core6 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
def clip(v,y):
 q=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 z=g.BRepAlgoAPI_Common(v,q);assert z.IsDone()
 return z.Shape()
def area(x):
 q=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(x,q,1e-9);return abs(q.Mass())
a=readmotor()[2];f=get('path/P6F.step')
b=BRepClass3d_SolidClassifier(a)
r=[]
for y in [-.25,-1.25,-2.01,-2.3,-4.2,-4.65,-5.6,-7.65,-8.4,-8.6,-9.5,-11.2,-15,-25,-30,-31.95]:
 ss=clip(f[0],y);count=0;err=0
 for v in g.walk(ss,g.TopAbs_EDGE):
  from OCP.BRepAdaptor import BRepAdaptor_Curve
  d=BRepAdaptor_Curve(g.TopoDS.Edge(v))
  for t in [.075,.33,.5,.9]:
   p=d.Value(d.FirstParameter()+t*(d.LastParameter()-d.FirstParameter()))
   b.Perform(p,1e-5);count+=1
   if b.State() not in [g.TopAbs_IN,g.TopAbs_ON]:err+=1
 r.append(dict(y=y,area=area(ss),nominal=area(clip(a,y)),samples=count,unmatched=err));print(r[-1],flush=True)
save6('profiles.csv',r)

