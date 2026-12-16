from pathlib import Path
import math,json,hashlib,csv
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import *
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Cylinder
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
def box(s):
 b=Bnd_Box();BRepBndLib.AddOptimal_s(s,b,False,False)
 return [round(v,6) for v in (*b.CornerMin().Coord(),*b.CornerMax().Coord())]
def read(p):
 r=STEPControl_Reader();assert int(r.ReadFile(str(p)))==1
 assert r.TransferRoots();return r.OneShape()
def walk(s,t):
 e=TopExp_Explorer(s,t)
 while e.More():
  yield e.Current()
  e.Next()
def mass(s):
 g=GProp_GProps();BRepGProp.VolumeProperties_s(s,g);return g.Mass()
d=Path(__file__).resolve().parent
import numpy as np
from OCP.gp import gp_Pnt,gp_Ax2,gp_Dir,gp_Trsf
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder,BRepPrimAPI_MakeBox
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut,BRepAlgoAPI_Fuse,BRepAlgoAPI_Common
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRep import BRep_Builder,BRep_Tool
from OCP.TopoDS import TopoDS_Compound
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.TopLoc import TopLoc_Location
from OCP.STEPControl import STEPControl_Writer,STEPControl_AsIs
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
import sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('E:/Paraxis')
old=root/'M4I2_20261216'
out=Path(sys.argv[2]) if len(sys.argv)>2 else d
def put(n,rows):
 with (out/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def compound(shapes):
 b=BRep_Builder();o=TopoDS_Compound();b.MakeCompound(o)
 for s in shapes:b.Add(o,s)
 return o
def cyl(r,z,h,x=0,y=0,axis=(0,0,1)):
 return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x,y,z),gp_Dir(*axis)),r,h).Shape()
def block(x,y,z,a,b,c):return BRepPrimAPI_MakeBox(gp_Pnt(x,y,z),a,b,c).Shape()
def ring(R,r,l,h):return cut(cyl(R,l,h),cyl(r,l-1,h+2))
def cut(s,t):return BRepAlgoAPI_Cut(s,t).Shape()
def union(s,t):return BRepAlgoAPI_Fuse(s,t).Shape()
def tx(s,M):
 t=gp_Trsf();t.SetValues(*M[:3].flatten());return BRepBuilderAPI_Transform(s,t,False).Shape()
def dist(s,t):
 q=BRepExtrema_DistShapeShape(s,t);assert q.IsDone();return q.Value()
def mesh(s):
 BRepMesh_IncrementalMesh(s,.075,False,.34,False)
 a=[]
 for face in walk(s,TopAbs_FACE):
  l=TopLoc_Location();q=BRep_Tool.Triangulation_s(TopoDS.Face(face),l)
  if q is None:continue
  t=l.Transformation()
  coords=[None]+[[round(x,4) for x in q.Node(j).Transformed(t).Coord()] for j in range(1,q.NbNodes()+1)]
  for i in range(1,q.NbTriangles()+1):
   for j in q.Triangle(i).Get():a+=coords[j]
 return a
def matrix(row):
 m=np.array(row[2:14],float);T=np.eye(4);T[:3,:3]=m[:9].reshape(3,3).T;T[:3,3]=1000*m[9:];return T
def file(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
