from short12 import *
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.gp import gp_Lin,gp_Pnt,gp_Dir
import hashlib
if __name__=='__main__':
 p=Path('E:/Paraxis/M4LR15_20261217')
 files={f:h for h,f in (l.split('  ',1)for l in (p/'SHA256.txt').read_text().splitlines())}
 for name in ['J15D35_fitted.step','J15D35_fitted.csv','thread/equivalent.csv']:
  assert hashlib.sha256((p/name).read_bytes()).hexdigest().upper()==files[name]
 parts=loadset(p/'J15D35_fitted')
 data=[]
 for station in keys:
  a,b=dims(station)
  def probe(tag,t,x,y,dx,dy,dz,ref):
   q=g.tx(parts[station+'_'+tag][0],np.linalg.inv(axis(*station)))
   h=IntCurvesFace_ShapeIntersector();h.Load(q,1e-7)
   h.Perform(gp_Lin(gp_Pnt(x,y,a-t),gp_Dir(dx,dy,dz)),0.,12.)
   vals=sorted(set(round(h.WParameter(i+1),8) for i in range(h.NbPnt())))
   for v in ref:
    u=min(vals,key=lambda z:abs(z-v))
    data.append(dict(station=station,tag=tag,t=t,x=x,y=y,dx=dx,dy=dy,dz=dz,expected=v,got=u,error=u-v))
    if abs(u-v)>1e-6:raise ValueError(data[-1],vals)
  probe('cap',0,0,5.54,0,0,-1,[2.05,2.35])
  probe('cap',0,0,6,0,0,-1,[5])
  probe('cap',2.2,0,0,0,1,0,[5.58])
  probe('cap',3.4,0,0,0,1,0,[5.2,6.6])
  probe('cap',0,6.12,0,0,0,-1,[2.58,4.22])
  probe('cap',0,7.80,0,0,0,-1,[2.14,2.45,4.35,4.66])
  probe('monobloc',0,4.50,0,0,0,-1,[2.585,4.215,5.35])
  probe('monobloc',4.55,0,0,0,1,0,[3.5,5.15])
  probe('pull',0,-8.25,0,0,0,-1,[2.16,4.64])
 out10('datum.csv',data)
 print(len(data),max(abs(t['error'])for t in data))
