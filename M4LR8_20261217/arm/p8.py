from kit import *
from armE import ax,loft,poly,rx,BRepOffsetAPI_ThruSections
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
import sys,hashlib
prev=Path('E:/Paraxis/M4LR7_20261217')
Q=xf(rx(np.deg2rad(60.))@np.diag([1.,-1.,-1.]))
P0=87.4;Y0=16.
def fork(x):
 rings=[]
 for l in (x,x+20):
  rings.append(g.union(ax(l-3,l+3,9),g.block(l-3,5,-6,6,11,12)))
 out=g.union(g.union(rings[0],g.block(x-3,12,-6,x+23-(x-3),6,12)),rings[1])
 return g.cut(out,ax(x-5,x+25,6))
def make(i,rad):
 start=90.4
 h=fork(start)
 tb=json.loads(Path('E:/Paraxis/M4K2_20261216/final_profile.json').read_text())['L'+str(i)]
 for j,row in enumerate(tb[2:5]):
  row[2:]=([[12.5,15],[13,15],[13,14.5]] if i==2 else [[13,14.5],[14,14.5],[14,14]])[j]
 stem=g.cut(g.union(ax(82 if i==2 else 66,96 if i==2 else 80,12),loft(tb[:5])),ax(55,102,9))
 stem=g.tx(stem,np.linalg.inv(Q))
 builder=BRepOffsetAPI_ThruSections(True,True,1e-7)
 builder.AddWire(poly(16,99.4,24,12))
 builder.AddWire(poly(22,87,16,12))
 builder.AddWire(g.TopoDS.Wire(g.tx(poly(*tb[4]),np.linalg.inv(Q))));builder.Build();assert builder.IsDone()
 q=g.union(g.union(h,builder.Shape()),stem)
 u=ShapeUpgrade_UnifySameDomain(q,True,True,False);u.Build();q=u.Shape()
 tool=BRepFilletAPI_MakeFillet(q)
 for e in g.walk(q,TopAbs_EDGE):
  e=TopoDS.Edge(e);c=BRepAdaptor_Curve(e)
  p=np.array([c.Value(k).Coord()for k in [c.FirstParameter(),c.LastParameter()]])
  if np.max(abs(p[:,:2]-[P0,Y0]))<1e-6:break
 else:raise ValueError('edge')
 tool.Add(rad,e);tool.Build();assert tool.IsDone()
 return g.tx(tool.Shape(),Q)
if __name__=='__main__':
 rad=float(sys.argv[1]);rows=[]
 for i in [2,3]:
  k='C'+str(i)
  for name in ['A'+k+'.step','mount.json','fe.py','refine.py']:
   assert hashlib.sha256((prev/'arm'/name).read_bytes()).hexdigest().upper()==next(row.split('  ')[0]for row in (prev/'SHA256.txt').read_text().splitlines()if row.endswith('  arm/'+name))
  v=get(prev/'arm'/('A'+k+'.step'))[0];w=make(i,rad)
  m=np.array(json.loads((prev/'arm/mount.json').read_bytes())[k])
  V,*C=precision(w)
  assert valid(w)[:2]==(1,True)
  print(i,V,precision(v)[0],flush=True)
  save('P'+k,[w]);save('LP'+k,[g.tx(w,m)])
  rows.append(dict(id='LA'+k,local='P'+k+'.step',V=V,m_g=V*.0027,x=C[0],y=C[1],z=C[2],rad=rad,delta=.0027*(V-precision(v)[0])))
 out10('P_mass.csv',rows)

