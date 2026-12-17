"""J10 replacement parts for J9. Dimensions in mm, mass in g, load in N."""
from kit import *
from pathlib import Path
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir
import hashlib
d=Path('E:/Paraxis/M4LR9_20261217')
def checkold(n):
 lines=(d/'SHA256.txt').read_text().splitlines()
 assert hashlib.sha256((d/n).read_bytes()).hexdigest().upper()==next(l.split('  ')[0].upper()for l in lines if l.replace(chr(92),'/').endswith('  '+n))
def frame(side,group):
 o=np.array([0,-125 if side=='L' else 125,0])
 a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
 u=np.array([0,1,0]);T=xf(np.column_stack((u,np.cross(a,u),a)),o)
 return o,a,T
def cone(r,R,z,h):
 return BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0,0,z),gp_Dir(0,0,1)),r,R,h).Shape()
from math import pi,asin,sin
def turn(j):return xf(np.diag([(-1.)**j,(-1.)**j,1.]))
def band(h,j,r=9.60,d=0.):
 y=r*sin(pi-9.60*(pi-asin(.65/9.60))/r)
 q=g.cut(g.ring(r+.30,r-.30,h+.285+j*.45,.35),g.block(0,-y,h-.1,14,2*y,2))
 return simple(g.tx(g.tx(q,xf(np.eye(3),[-d,0,0.])),turn(j)))
def halfs(h):
 q=g.ring(10.,6.53,h,1.37)
 q=g.cut(q,g.ring(10.5,9.30,h+.245,.88))
 q=g.cut(g.cut(q,cone(6.74,6.52,h-.02,.22)),cone(6.52,6.74,h+1.17,.22))
 for j in range(2):
  z=h+j*.690
  stem=g.block(9.15,-.45,z,.97,.90,.68)
  # outer cap and outboard flange integrated
  cap=simple(g.BRepAlgoAPI_Common(g.ring(10.30,9.98,z,.68),g.block(9.,-1.35,h,2.,2.7,2.)).Shape())
  q=g.union(q,g.tx(g.union(stem,cap),turn(j)))
 return [simple(g.BRepAlgoAPI_Common(q,g.block(y,-11,80,11,22,3)).Shape())for y in [.05,-11.05]]
def loadpair(tag):
 return dict(zip([r['id']for r in readcsv(str(tag)+'.csv')],get(str(tag)+'.step'),strict=True))
def loadold():
 for n in ['L09Q_E0.step','L09Q_E0.csv']:checkold(n)
 return loadpair(d/'L09Q_E0')
if __name__=='__main__':
 checkold('hub/J9.csv')
 old={r['id']:float(r['g'])for r in readcsv(d/'hub/J9.csv')}
 new={}
 for side in 'LR':
  h=80.58 if side=='L' else 80.05
  hs=halfs(h)
  for group in 'CD':
   k=side+group+'_';o,a,T=frame(side,group)
   for j in range(2):
    new[k+'half'+str(j+1)]=g.tx(hs[j],T)
    new[k+['thrust','thrust2'][j]]=g.tx(band(h,j),T)
 save('J10',list(new.values()))
 new2=dict(zip(new,get('J10.step'),strict=True))
 rows=[]
 for k,q in new2.items():
  m,x,y,z=precision(q);dv=m-precision(new[k])[0]
  assert valid(q)[:2]==(1,True) and abs(dv)<.001
  rows.append(dict(id=k,V=m,delta=dv,g=m*.00785,x=x,y=y,z=z,old_g=old.get(k,0),net_g=m*.00785-old.get(k,0)))
 out10('J10.csv',rows)
 print('mass',sum(x['net_g']for x in rows),flush=True)
 allq={**loadold(),**new2}
 allq['LAC2']=get('../arm/LRC2.step')[0]
 allq['RAC2']=g.tx(allq['LAC2'],xf(np.eye(3),[0.,250.,0.]))
 boxmap={k:np.array(g.box(q)).reshape(2,3) for k,q in allq.items()}
 rows=[];seen=set()
 for i,q in new2.items():
  for j,t in allq.items():
   if i==j or (j,i) in seen:continue
   a,b=boxmap[i],boxmap[j]
   if max(max(a[0]-b[1]),max(b[0]-a[1]))>0.6:continue
   seen.add((i,j))
   g0=g.dist(q,t)
   rows.append(dict(i=i,j=j,V=common6(q,t) if g0<1e-6 else 0,gap=g0))
 out10('touch10.csv',rows)
 print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
 assert max(x['V']for x in rows)<1e-5
