from short12 import *
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GeomAbs import GeomAbs_Circle
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from hashlib import sha256
base=Path('E:/Paraxis/M4LR18_20261217')
for s in ['.csv','.step']:
 p=base/('J18C_fitted'+s)
 assert sha256(p.read_bytes()).hexdigest().upper()+'  '+p.name in (base/'SHA256.txt').read_text().splitlines()
f=loadset(base/'J18C_fitted')
rows=[]
for k in keys:
 a,b=dims(k)
 for part in ('monobloc','sleeve'):
  x=g.tx(f[k+'_'+part][0],np.linalg.inv(axis(*k)))
  v=[]
  for ed in g.walk(x,TopAbs_EDGE):
   cr=BRepAdaptor_Curve(TopoDS.Edge(ed))
   if cr.GetType()!=GeomAbs_Circle:continue
   circle=cr.Circle(); c=circle.Location().Coord()
   if abs(c[-1]-b)>1e-4 or np.hypot(*c[:2])>1e-4:continue
   v.append(round(circle.Radius(),6))
   rows.append(dict(key=k,part=part,b=b,z=c[-1],r=circle.Radius(),arc=cr.LastParameter()-cr.FirstParameter()))
  print(k,part,sorted(v))
out10('shoulder.csv',rows)
