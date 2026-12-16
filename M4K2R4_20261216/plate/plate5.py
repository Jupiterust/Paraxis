from pathlib import Path
import math, json, geom as g
base=Path("D:/下载/joint motor.step")
orig=Path("E:/Paraxis/M4K2R3_20261216/fixed")
def motor():
 assert g.file(base)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
 return list(g.walk(g.read(base),g.TopAbs_SOLID))
def pad():
 def C(r,x,y=-42.6,h=2.5):return g.cyl(r,0,h,x,y,(0,1,0))
 u=g.union(g.union(C(3.4,42),g.block(42,-42.6,-3.2,11,2.5,6.4)),C(4.35,53))
 return g.cut(g.cut(u,C(1.25,42,-43,4)),C(3.05,53,-43,4))
def local():
 u=pad();p=motor()[1]
 for n in range(6):
  a=math.pi*n/3;c,s=math.cos(a),math.sin(a)
  v=g.tx(u,g.np.array([[c,0,-s,0],[0,1,0,0],[s,0,c,0],[0,0,0,1]]))
  p=g.union(p,v)
 assert len(list(g.walk(p,g.TopAbs_SOLID)))==1 and g.BRepCheck_Analyzer(p).IsValid()
 return next(g.walk(p,g.TopAbs_SOLID))
def common(a,b):
 u=g.BRepAlgoAPI_Common(a,b);assert u.IsDone()
 return sum(abs(g.mass(o)) for o in g.walk(u.Shape(),g.TopAbs_SOLID))
if __name__=="__main__":
 b=local();w=g.STEPControl_Writer();assert int(w.Transfer(b,g.STEPControl_AsIs))==1 and int(w.Write('plate5.step'))==1
 r=g.read("plate5.step");assert g.BRepCheck_Analyzer(r).IsValid() and len(list(g.walk(r,g.TopAbs_SOLID)))==1 and abs(g.mass(r)-g.mass(b))<.01
 a=motor();print("g,box",g.mass(b)*.0027,g.box(b),flush=True)
 res=dict(base=g.file(base),V0=g.mass(a[1]),V=g.mass(r),Vdelta=g.mass(r)-g.mass(b),PadArea=g.mass(pad())/2.5,gAl=g.mass(r)*.0027,box=g.box(r))
 for n,o in [('shell',a[2]),('PCB',a[3]),('wire',g.read(orig/'WireEnvelope.step'))]:
  res[n]=dict(mm=g.dist(r,o),mm3=common(r,o))
 print(res,flush=True)
 Path('body.json').write_text(json.dumps(res,indent=2))
