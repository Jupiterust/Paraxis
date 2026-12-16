from datum import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
D=Path(__file__).resolve().parent
assert sha(d5/'SHA256.txt')=='C2A70D675AFD107D588B6E9332319A6EB6AAE946BD093671DAE645608246FE5A'
ck={k:v for v,k in [a.split('  ',1) for a in (d5/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()]}
for f in ['datum.py','loads5.csv','sources.json','full.csv','cyl.csv','bearing/loads.csv','bearing_seat.csv']:
 assert sha(d5/f)==ck[f]
assert sha(src/'关节电机-装配体.STEP')=='9D5D52074CB45CD17F1D601516E499754087D617153A8377A4ED93291A935B62'
def save(k,rows):
 with (D/k).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def intersect(a,b):
 c=g.BRepAlgoAPI_Common(a,b);assert c.IsDone()
 return c.Shape()
def volume(sh):return sum(abs(vol(u)) for u in g.walk(sh,g.TopAbs_SOLID))
def area(sh):
 b=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(sh,b,1e-8);return b.Mass()
def sliceY(sh,y):
 p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-100,100,-100,100).Face()
 return intersect(sh,p)
def disc(r,l=-5,h=1):return bolt(r,[0,0,0],l,h)
def ring(ri,ro,l,h):return g.cut(disc(ro,l,h),disc(ri,l-1,h+1))
def full():
 a=assembly();assert len(a)==138
 for i,r in enumerate(readcsv(d5/'full.csv')):assert abs(float(r['volume'])-vol(a[i]))<1e-5
 return a
if __name__=='__main__':
 a=full();b=a[0]
 for y in [-4.45,-3,-2.01,-1.5,-.501,-.3,0]:
  q=sliceY(b,y)
  print(y,[(p,round(area(intersect(q,ring(ri,p,-6,1))),3),round(math.pi*(p**2-ri**2),3))for ri,p in [(27.55,29.2),(29.2,34.8),(34.8,35.0),(35.0,35.1),(35.1,36),(36,36.5),(36.5,37)]],flush=True)
 for i in (0,41,42,44,45,52):
  for j,f in enumerate(g.walk(a[i],g.TopAbs_FACE)):
   q=g.box(f)
   if q[4]-q[1]<1e-5 and max(abs(v)for v in q)>20 and area(f)>5:
    print(i,j,q,round(area(f),3),flush=True)
 for i,j,y in [(41,42,-6.5),(45,42,-18.5),(52,41,-.5),(44,45,-24.5),(0,42,-4.5)]:
  u=intersect(sliceY(a[i],y),sliceY(a[j],y))
  print(i,j,y,area(u),[g.box(f) for f in g.walk(u,g.TopAbs_FACE)][:3],flush=True)

