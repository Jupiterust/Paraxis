from pathlib import Path
import sys,math,numpy as np,hashlib
import geom as g
from functools import lru_cache
src=Path('D:/下载/joint motor.step')
folder=Path(__file__).resolve().parent
@lru_cache(None)
def motor4():
 assert g.file(src)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
 return list(g.walk(g.read(src),g.TopAbs_SOLID))
def point(r,a):
 return r*math.cos(math.radians(a)),r*math.sin(math.radians(a))
def local():
 def c(r,x=0,z=0,l=-44.1,h=-40.1):return g.cyl(r,z,h-l,x,l,(0,1,0))
 b=g.cut(c(52.5),c(45,l=-45,h=-39))
 for a in range(0,360,60):
  x,z=point(53,a);b=g.union(b,c(5,x,z));b=g.cut(b,c(1.7,x,z,-45,-39))
  x,z=point(49,a+9)
  b=g.cut(b,c(1.7,x,z,-45,-39))
 b=g.cut(b,c(5,*point(53,340),-45,-39))
 a=math.radians(20);co,si=math.cos(a),math.sin(a);T=np.eye(4);T[:3,:3]=np.array([[co,0,-si],[0,1,0],[si,0,co]])
 wire=g.tx(g.union(g.block(26.6,-48.2,-5.8,9,2.9,11.6),g.block(35,-47.9,-2,27,2.3,4)),T)
 return {'MetalPlate':motor4()[1],'RearRing':b,'WireEnvelope':wire}
if __name__=='__main__':
 for k,s in local().items():
  print(k,g.box(s),g.mass(s),g.mass(s)*.0027,g.BRepCheck_Analyzer(s).IsValid(),len(list(g.walk(s,g.TopAbs_SOLID))),flush=True)



