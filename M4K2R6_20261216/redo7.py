from common7 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepAdaptor import BRepAdaptor_Curve
a=get('light/P7A.step')
plate=get(old/'direct.step');print('direct',len(plate),[(g.box(v),vol(v))for v in plate[:2]])
print('plate in model',[(k,vol(v)) for k,v in base7().items()if k=='M1_1'])
s=readmotor()[2]
for y in [-32.1,-4.5]:
 plane=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 def com(v,w):
  op=g.BRepAlgoAPI_Common(v,w);assert op.IsDone();return op.Shape()
 face=com(plane,a[0] if y==-4.5 else plate[0])
 for t in a[14:]:
  ar=com(com(t,plane),face);p=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(ar,p,1e-8);print(y,p.Mass())
# native surface sample of each edge as well as per-face grid trimmed to solid boundary
from OCP.BRepClass import BRepClass_FaceClassifier
b=BRepClass3d_SolidClassifier(s)
for ix in (0,1):
 count=bad=0
 for f in g.walk(a[ix],g.TopAbs_FACE):
  face=g.TopoDS.Face(f);sf=g.BRepAdaptor_Surface(face)
  for u in np.linspace(sf.FirstUParameter(),sf.LastUParameter(),6)[1:-1]:
   for v in np.linspace(sf.FirstVParameter(),sf.LastVParameter(),6)[1:-1]:
    p=sf.Value(u,v)
    if BRepClass_FaceClassifier(face,p,1e-6).State()!=g.TopAbs_IN:continue
    b.Perform(p,.0001);count+=1;bad+=b.State() not in (g.TopAbs_IN,g.TopAbs_ON)
 print('face grid',ix,count,bad)
