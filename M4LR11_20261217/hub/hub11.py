"""J11 replacement parts for J10. Dimensions in mm, mass in g, load in N."""
from kit import *
from pathlib import Path
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone
from OCP.gp import gp_Ax2,gp_Pnt,gp_Dir
import hashlib
d=Path('E:/Paraxis/M4LR10_20261217')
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
def local(h):
 q=g.ring(7.83,6.53,h,1.37)
 q=g.cut(g.cut(q,cone(6.74,6.52,h-.02,.22)),cone(6.52,6.74,h+1.17,.22))
 hs=[simple(g.BRepAlgoAPI_Common(q,g.block(y,-11,80,11,22,3)).Shape())for y in [.05,-11.05]]
 slot=g.cut(g.ring(9.,7.02,82.,14.),g.ring(8.51,7.77,81.5,2.18))
 lip=g.union(g.ring(9.,7.02,66.,14.),g.ring(8.37,7.91,79.8,3.02))
 return dict(half1=hs[0],half2=hs[1],b2=simple(slot),b3=simple(lip))
def loadpair(tag):
 return dict(zip([r['id']for r in readcsv(str(tag)+'.csv')],get(str(tag)+'.step'),strict=True))
def loadold():
 for n in ['L10R_E0.step','L10R_E0.csv']:checkold(n)
 return loadpair(d/'L10R_E0')
if __name__=='__main__':
 checkold('hub/J10.csv')
 old={r['id']:float(r['V'])*.00785 for r in readcsv(d/'L10R_E0.csv')}
 new={}
 for side in 'LR':
  h=80.58 if side=='L' else 80.05
  hs=local(h)
  for group in 'CD':
   k=side+group+'_';o,a,T=frame(side,group)
   for name,q in hs.items():
    new[k+name]=g.tx(q,T)
 save('J11',list(new.values()))
 new2=dict(zip(new,get('J11.step'),strict=True))
 rows=[]
 for k,q in new2.items():
  m,x,y,z=precision(q);dv=m-precision(new[k])[0]
  assert valid(q)[:2]==(1,True) and abs(dv)<.001
  rows.append(dict(id=k,V=m,delta=dv,g=m*.00785,x=x,y=y,z=z,old_g=old.get(k,0),net_g=m*.00785-old.get(k,0)))
 out10('J11.csv',rows)
 removed=[dict(id=k,g=v)for k,v in old.items()if k.endswith(('thrust','thrust2'))]
 out10('deleted.csv',removed)
 print('mass',sum(x['net_g'] for x in rows)-sum(x['g']for x in removed),flush=True)
 allq={**loadold(),**new2}
 for t in removed:del allq[t['id']]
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
 out10('touch11.csv',rows)
 print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
 assert max(x['V']for x in rows)<1e-5
