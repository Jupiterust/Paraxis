from evidence import *
from common4 import *
k4=d4;d5=Path(__file__).resolve().parent
check(k4/'SHA256.txt','A9FAB6E9FC609E94A092D995DB6CCDF12FE2F28A6488C59156ED8D736C35179A')
def save5(name,rows):
 with (d5/name).open('w',encoding='utf-8-sig',newline='') as file:
  w=csv.DictWriter(file,list(rows[0]));w.writeheader();w.writerows(rows)
def get(p):return list(g.walk(g.read(p),g.TopAbs_SOLID))
def assembly():return get(src/'关节电机-装配体.STEP')
def collect(a):
 res=[]
 for i,v in enumerate(a):
  for f in g.walk(v,g.TopAbs_FACE):
   s=g.BRepAdaptor_Surface(g.TopoDS.Face(f))
   if s.GetType()!=g.GeomAbs_Cylinder:continue
   c=s.Cylinder();q=c.Axis()
   if abs(q.Direction().Y())<.999999:continue
   x,_,z=q.Location().Coord();v0=g.box(f)
   res.append(dict(key=i,d=round(c.Radius()*2,5),lo=v0[1],hi=v0[4],x=x,z=z,r=math.hypot(x,z),az=np.rad2deg(math.atan2(z,x))%360))
 return res
if __name__=='__main__':
 a=assembly();print(len(a));z=collect(a)
 save5('cyl.csv',z);b=[]
 for i,v in enumerate(a):
  x=g.box(v);q=dict(key=i,volume=vol(v),xmin=x[0],ymin=x[1],zmin=x[2],xmax=x[3],ymax=x[4],zmax=x[5]);b.append(q)
  if x[3]-x[0]>40 or x[4]>=0:print(i,round(q['volume'],3),x)
 save5('full.csv',b)
 print([(w['key'],w['az'],w['lo'],w['hi']) for w in z if abs(w['r']-16)<.01 and abs(w['d']-3.3)<.01])
