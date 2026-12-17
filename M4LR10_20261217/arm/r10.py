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
 R=3.5
 x,y=82.-R,12.30
 l=77.5
 alpha=np.arctan2(17-y,l-x)-np.arccos(R/np.hypot(l-x,17-y))
 y1=y+R*np.tan(alpha/2.)
 tb[:3]=[[7.8,89.,14.,15.],[y1,88.5,13.,15.],[17.,84.5,14.,15.]]
 print('profile',tb[:5],'tangent',x+R*np.cos(alpha),y+R*np.sin(alpha))
 w=loft(tb[:5])
 tool=BRepFilletAPI_MakeFillet(w)
 for e in g.walk(w,TopAbs_EDGE):
  e=TopoDS.Edge(e);c=BRepAdaptor_Curve(e)
  p=np.array([c.Value(k).Coord()for k in [c.FirstParameter(),c.LastParameter()]])
  if np.max(abs(p[:,:2]-[82.,y1]))<1e-6:break
 else:raise ValueError('eye')
 tool.Add(R,e)
 for e in g.walk(w,TopAbs_EDGE):
  e=TopoDS.Edge(e);c=BRepAdaptor_Curve(e)
  p=np.array([c.Value(k).Coord()for k in [c.FirstParameter(),c.LastParameter()]])
  if np.max(abs(p[:,:2]-[82.5,24]))<1e-6:break
 else:raise ValueError('stem')
 tool.Add(5.,e);tool.Build();assert tool.IsDone()
 stem=g.cut(g.union(ax(82,96,12),tool.Shape()),ax(55,102,9))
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
 base=Path('E:/Paraxis/M4LR9_20261217/arm')
 w=make(2,4)
 m=np.array(json.loads((prev/'arm/mount.json').read_bytes())['C2'])
 old=precision(get(base/'LQC2.step')[0])[0]
 assert valid(w)[:2]==(1,True)
 save('RC2',[w]);save('LRC2',[g.tx(w,m)])
 rows=[]
 for name in ['RC2','LRC2','twice']:
  a=get(name+'.step')[0]
  if name=='LRC2':save('twice',[a])
  v,*c=precision(a)
  row=dict(id=name,V=v,x=c[0],y=c[1],z=c[2],m_g=v*.0027,delta_g=(v-old)*.0027,dV=v-precision(w)[0],valid=str(valid(a)[:2]))
  print(row)
  rows.append(row)
  assert abs(row['dV'])<1e-4 and valid(a)[:2]==(1,True)
 out10('readbackR.csv',rows)



