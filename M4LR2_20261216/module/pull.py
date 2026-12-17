from makeL import *
from split import ears,rot as project,l
def readframe(tag):return dict(zip([x['id']for x in readcsv(l/'frameB.csv')],get(l/'L01B_frame.step'),strict=True))
from scipy.spatial import ConvexHull
arms=sims()
targets=[]
for s in 'LR':
 for k,t in poses(ref,s,arms).items():
  if k[0]in 'ABHCDS':
   v=np.array(g.mesh(arms[k])).reshape(-1,3)
   u=pts(v,t);targets.append((s+k,obj(fmodel(v),t),u.min(0),u.max(0)))
def minGap(p):
 h=ConvexHull(p)
 a=obj(fmodel(p[h.simplices].reshape(-1,3)),np.eye(4))
 v0=p.min(0);v1=p.max(0)
 r=999
 for k,z,x,y in targets:
  b=max(max(x-v1),max(v0-y))
  if b<r:
   h1=gap(a,z)[0]
   if h1<r:r=h1;tag=k
 return tag,r
for tag in ['B']:
 f=readframe(tag);rows=[]
 for k,T in A.items():
  a=f['seat'+k];sgn=-T[1,1];adj=min((z for z in A if z!=k),key=lambda z:abs(mid(z)-mid(k)))
  b=f['seat'+adj]
  # remove rails, own loom and fasteners. keep opposite adapter
  p=np.array(g.mesh(a)).reshape(-1,3)
  p=np.vstack([p]+[np.array(np.meshgrid([58,82.7],[mid(k)-6,mid(k)+6],[-16.15,16.15])).reshape(3,-1).T@project(b) for b in [110,170]])
  p=p[ConvexHull(p).vertices];p1=p+[0,11.4*sgn,0]
  lab,r=minGap(np.vstack((p,p1)))
  lab1,r1=minGap(np.vstack((p1,p1+[0,0,125])))
  rows.append(dict(motor=k,armAx=lab,dAx=r,armUp=lab1,dUp=r1))
  print(rows[-1],flush=True)
 out10('pull.csv',rows)

