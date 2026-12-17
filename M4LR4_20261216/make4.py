from body3 import *
from profile4 import zones
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeWire,BRepBuilderAPI_MakeEdge,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Pnt,gp_Vec
from OCP.Geom import Geom_BezierCurve
from OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt
C=Path('E:/Paraxis/M4LR3_20261216')
def corrugate():
 w=BRepBuilderAPI_MakeWire()
 def edge(seq):
  pts=[gp_Pnt(61,y,z)for y,z in seq]
  if len(seq)==2:a=BRepBuilderAPI_MakeEdge(*pts)
  else:
   p=TColgp_Array1OfPnt(1,len(pts))
   for j,x in enumerate(pts):p.SetValue(j+1,x)
   a=BRepBuilderAPI_MakeEdge(Geom_BezierCurve(p))
  w.Add(a.Edge())
 path=[]
 for j,(x,y) in enumerate(zones):
  path.append([(x,13),(y,13)])
  if j<len(zones)-1:
   a=zones[j+1][0]
   path.append([(y+4*i/5,13 if i<3 else 12.3)for i in range(6)])
   path.append([(y+4,12.3),(a-4,12.3)])
   path.append([(a-4+4*i/5,12.3 if i<3 else 13)for i in range(6)])
 for s in path:edge(s)
 edge([(254,13),(254,-13)])
 for s in path[::-1]:edge([(y,-z)for y,z in s[::-1]])
 edge([(-254,-13),(-254,13)])
 q=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire()).Face(),gp_Vec(22,0,0)).Shape()
 q=g.cut(q,g.block(61.8,-255,-11.5,20.4,510,23))
 for y in stations:
  for x in rads:q=g.cut(q,g.cyl(3.01,-14,28,x,y))
 return simple(q)
def fork(y,off,left):
 z=16.47-off
 a=g.block(63.15,y-3.45,z,17.7,6.90,.60)
 for n in rads:
  a=g.cut(a,g.union(g.cyl(2.01,z-.1,1,n,y),g.block(n-2.01,y,z-.1,4.02,4,1)))
 a=g.cut(a,g.cyl(1.1,z-.1,1,72,y))
 if not left:a=g.tx(a,xf(np.diag([-1.,-1.,1.]),[144,2*y,0]))
 return simple(a)
def frame4():
 d={r['id']:v for r,v in zip(readcsv(C/'readI.csv'),get(C/'L03I.step'),strict=True)if not r['id'].startswith('clip')}
 q=corrugate()
 for b in angles:
  d['rail%d'%b]=g.tx(q,orient(b))
  for k,y in zip(A,stations):
   off=.8 if strong(k[1],b) else 0
   # washer under key as original; add central spacer under retaining screw
   z=16.15-off
   a=fork(y,off,(k[0]=='L')==(b==110))
   boss=g.cut(g.cyl(1.75,z,.32,72,y),g.cyl(1.1,z-.01,.35,72,y))
   a=simple(g.union(a,boss))
   screw=simple(g.union(g.cyl(1,z+.92-2.8,2.8,72,y),g.cyl(1.8,z+.92,1.25,72,y)))
   if b==170:
    T=xf(np.diag([1.,-1.,-1.]),[0,2*y,0]);screw=g.tx(screw,T);a=g.tx(a,T)
   d[f'key_{k}_{b}']=g.tx(a,orient(b)); d[f'bolt_{k}_{b}']=g.tx(screw,orient(b))
   d['seat'+k]=simple(g.cut(d['seat'+k],disk(b,72,y,z-2.01 if b==110 else -z-.1,2.11,1)))
 return d
def precision(q):
 p=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(q,p,1e-9);return np.array([p.Mass(),*p.CentreOfMass().Coord()])
def write(q,tag):
 rows=[];k='L04'+tag
 w=g.STEPControl_Writer();assert int(w.Transfer(g.compound(list(q.values())),g.STEPControl_AsIs))==1 and int(w.Write(k+'.step'))==1
 for (name,v),x in zip(q.items(),get(k+'.step'),strict=True):
  V,a,b,c=precision(x);delta=V-precision(v)[0];s=valid(x)[:2]
  rho=7.85 if name.startswith(('pin','key','bolt','washer')) else 2.70
  rows.append(dict(id=name,V=V,delta=delta,valid=int(s==(1,True)),frame_g=V*rho*.001 if tag=='R' else '',x=a,y=b,z=c))
 out10('read'+tag+'.csv',rows)
 print(tag,len(rows),max(abs(v['delta'])for v in rows),sum(v['valid']for v in rows),flush=True)
def get4(tag='R'):
 return {r['id']:q for r,q in zip(readcsv('read'+tag+'.csv'),get('L04'+tag+'.step'),strict=True)}
def top():
 return {'bay_'+r['id']:q for r,q in zip(readcsv('tray/lock.csv'),get('tray/lock.step'),strict=True)}
if __name__=='__main__':
 f=frame4()
 for j in '1234':save('Rseat'+j,[f['seatL'+j]])
 write(f,'R')


