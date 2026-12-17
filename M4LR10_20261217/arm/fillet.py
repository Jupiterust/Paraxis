from kit import *
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopoDS import TopoDS
from OCP.TopAbs import TopAbs_FACE
from OCP.gp import gp_Pnt,gp_Vec
from OCP.GeomAbs import GeomAbs_BSplineSurface
from math import *
A=np.array([82.5,24]);a=unit(np.array([-9.,7.]));b=unit(np.array([-5.,20.]))
theta=acos(a@b);L=5*tan(theta/2)
x=A-a*L;y=A+b*L;C=x+5*np.array([a[1],-a[0]])
print('tangent',x,y,'center',C,'angle',degrees(theta),'toe growth',5*(1/cos(theta/2)-1))
m=np.array(json.loads(Path('E:/Paraxis/M4LR7_20261217/arm/mount.json').read_bytes())['C2'])
results=[]
for name in ['RC2','LRC2','twice']:
 w=get(name+'.step')[0]
 if name!='RC2':w=g.tx(w,np.linalg.inv(m))
 for f in g.walk(w,TopAbs_FACE):
  s=BRepAdaptor_Surface(TopoDS.Face(f))
  if s.GetType()!=GeomAbs_BSplineSurface:continue
  u1,u2=s.FirstUParameter(),s.LastUParameter();v1,v2=s.FirstVParameter(),s.LastVParameter()
  vm=(v1+v2)/2
  if np.linalg.norm(np.array(s.Value(u1,vm).Coord())-np.r_[x,0])<1e-3 and np.linalg.norm(np.array(s.Value(u2,vm).Coord())-np.r_[y,0])<1e-3:break
 else:raise ValueError(name)
 series=[]
 for u in np.linspace(u1,u2,201):
  p=gp_Pnt();vs=[gp_Vec() for _ in range(5)]
  s.D2(u,vm,p,*vs)
  xyz=np.array(p.Coord());t=np.array(vs[0].Coord());tt=np.array(vs[2].Coord())
  R=np.linalg.norm(t)**3/np.linalg.norm(np.cross(t,tt))
  dev=np.linalg.norm(xyz[:2]-C)-5
  series.append(dict(name=name,u=u,x=xyz[0],y=xyz[1],z=xyz[2],R=R,dev=dev,slope=t[0]/t[1]))
 print(name,min(k['R']for k in series),max(k['R']for k in series),max(abs(k['dev'])for k in series),series[0]['slope'],series[-1]['slope'])
 results+=series
out10('fillet.csv',results)
