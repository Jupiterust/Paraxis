from core6 import *
from OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common,BRepAlgoAPI_Cut
a=readmotor()[2];f=get('path/P6F.step')
def make(A,B,alg,e):
 z=alg();l=TopTools_ListOfShape();l.Append(A);z.SetArguments(l);l=TopTools_ListOfShape();l.Append(B);z.SetTools(l);z.SetFuzzyValue(e);z.Build()
 if not z.IsDone():return -1
 s=z.Shape();return sum(abs(vol(x))for x in g.walk(s,g.TopAbs_SOLID)),g.BRepCheck_Analyzer(s).IsValid()
for e in [1e-6,1e-5,1e-4]:
 print(e,make(f[0],a,BRepAlgoAPI_Common,e),make(f[0],a,BRepAlgoAPI_Cut,e),vol(f[0]),flush=True)


