import geom as g
from axes import *
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon
from OCP.gp import gp_Pnt
import fcl
def poly(y,x,t,w):
 p=BRepBuilderAPI_MakePolygon()
 for dx,dz in [(-1,-1),(1,-1),(1,1),(-1,1)]:p.Add(gp_Pnt(x+t*dx/2,y,w*dz/2))
 p.Close();return p.Wire()
def loft(table):
 builder=BRepOffsetAPI_ThruSections(True,True,1e-7)
 for a in table:builder.AddWire(poly(*a))
 builder.CheckCompatibility(False);builder.Build();assert builder.IsDone()
 return builder.Shape()
def ln(p,v,r,l,h):return g.cyl(r,p[2]+l*v[2],h-l,p[0]+l*v[0],p[1]+l*v[1],tuple(v))
def ax(a,b,r):return g.cyl(r,0,b-a,a,0,(1,0,0))
def build(j,i):
 c=j=='C';u=i==2
 angle=np.radians(60 if c else 65)
 v=np.array([np.cos(angle),np.sin(angle),0]);q=np.array([v[1],-v[0],0.])
 l,h=(96.25,101.594) if c else (84.7,90.5)
 l1,h1=(82,96) if u else (66,80)
 w=(16 if c else 14)
 x=76 if u else 71
 t=12 if c else 10
 tab=[(7.8,(l1+h1)/2,13,12),(12,(l1+h1)/2,14,14),(17,83 if u else 72,t,w),(24,x,t,w)]
 if c:
  tab.extend([(44,71 if u else 67,12,15),(62,64.5,13,16),(72,61,12,16),(80,57.7,10,13),(85,50.8,5,8)])
 else:
  tab.extend([(40,67 if u else 65,10,13),(60,53,11,14),(70,44,11,14),(79,37.5,6,9)])
 eye=ln(np.zeros(3),v,6,l,h)
 # upper joint face independent from arm
 shape=g.union(ax(l1,h1,12),loft(tab))
 shape=g.union(shape,eye)
 if c:shape=g.cut(shape,ln(np.zeros(3),v,6.65,75,96.62))
 shape=g.cut(shape,ax(55,102,9))
 shape=g.cut(shape,ln(np.zeros(3),v,2.55,l-12,h+12))
 assert g.BRepCheck_Analyzer(shape).IsValid() and len(list(g.walk(shape,g.TopAbs_SOLID)))==1
 return shape,tab
def fmodel(tris):
 pts=np.array(tris,dtype=float).reshape(-1,3)
 ob=fcl.BVHModel();ob.beginModel(len(pts)//3,len(pts));ob.addSubModel(pts,np.arange(len(pts)).reshape(-1,3));ob.endModel();return ob
def obj(model,T):return fcl.CollisionObject(model,fcl.Transform(T[:3,:3].copy(),T[:3,3].copy()))
def gap(a,b):
 d=fcl.DistanceResult()
 distance=fcl.distance(a,b,fcl.DistanceRequest(enable_nearest_points=True),d)
 return distance,d.nearest_points
def test(tag):
 items={};parts={};tabs={}
 for j in 'CD':
  for i in (2,3):
   k=name(j,i)[2:];parts[k],tabs[k]=build(j,i)
   items[k]=fmodel(g.mesh(parts[k]))
 top={k:fmodel(meshes[k]) for k in roles if k[2:] not in items}
 rows=[];nearest={}
 for n,t in scenes.items():
  cur={k:obj(v,xf(rot(t,k),1000*t[k][9:12])) for k,v in top.items()}
  arm={}
  for side in 'LR':
   for j in 'CD':
    for i in (2,3):
     k=name(j,i,side);T=place(t,j,i,side)
     arm[k]=(obj(items[k[2:]],T),T)
  for k,(a,T) in arm.items():
   for key,b in [*cur.items(),*((l,r[0]) for l,r in arm.items() if l>k)]:
    d,p=gap(a,b);x,y,z=T[:3,:3].T@(p[0]-T[:3,3]) if d>0 else [0,0,0]
    rows.append(dict(scene=n,arm=k,other=key,mm=d,x=x,y=y,z=z))
    pair=k[2:],key[2:] if k[0]==key[0] else key
    if pair not in nearest or nearest[pair][0]>d:nearest[pair]=(d,n,*np.round([x,y,z],2).tolist())
 save(tag+'.csv',rows)
 for pair,val in nearest.items():
  if val[0]<3:print(pair,val)
 print('hits',sum(r['mm']<=0 for r in rows))
 return parts,tabs
if __name__=='__main__':test('armC')
