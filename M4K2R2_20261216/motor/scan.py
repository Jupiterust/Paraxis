from pathlib import Path
import sys,json,csv,hashlib,math
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from geom import *
from OCP.GeomAbs import GeomAbs_Plane
from src import meshes,B,scenes
from collections import Counter
base=Path(__file__).resolve().parent
source=Path('D:/下载/joint motor.step')
if len(sys.argv)>1:source=Path(sys.argv[1])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert sha(source)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
def save(path,rows):
 with (base/path).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def bounds(s):
 return dict(zip(['x0','y0','z0','x1','y1','z1'],box(s)))
parts=list(walk(read(source),TopAbs_SOLID))
assert len(parts)==4
b=[];c=[];z=[]
for i,t in enumerate(parts):
 b.append(dict(i=i,name=['输出法兰','固定板','打印壳体','编码器总成'][i],valid=BRepCheck_Analyzer(t).IsValid(),**bounds(t),mm3=mass(t)))
 for j,h in enumerate(walk(t,TopAbs_FACE)):
  f=TopoDS.Face(h);s=BRepAdaptor_Surface(f)
  if s.GetType()==GeomAbs_Cylinder:
   x=s.Cylinder();u,v,w=x.Axis().Direction().Coord()
   p,q,r=x.Location().Coord()
   c.append(dict(i=i,j=j,dia=round(2*x.Radius(),6),x=round(p,6),z=round(r,6),pcd=round(2*math.hypot(p,r),6),angle=round(math.degrees(math.atan2(r,p))%360,6),sweep=round(math.degrees(s.LastUParameter()-s.FirstUParameter()),6),ux=round(u,6),uy=round(v,6),uz=round(w,6),**bounds(f)))
  if s.GetType()==GeomAbs_Plane:
   u,v,w=s.Plane().Axis().Direction().Coord()
   g=GProp_GProps();BRepGProp.SurfaceProperties_s(f,g)
   z.append(dict(i=i,j=j,area=round(g.Mass(),6),ux=round(u,6),uy=round(v,6),uz=round(w,6),**bounds(f)))
save('bodies.csv',b);save('cylinders.csv',c);save('planes.csv',z)
for i in range(4):
 print(b[i]);print(Counter((r['dia'],r['pcd'],r['y0'],r['y1']) for r in c if r['i']==i and abs(r['uy'])>.99).most_common(35))
 print([(r['j'],r['area'],r['y0']) for r in sorted(z,key=lambda x:-x['area']) if r['i']==i and abs(r['uy'])>.99][:12])
p=meshes['L.M1'];print('ref',p.min(0),p.max(0))
print('M1',scenes['E0']['L.M1'])
