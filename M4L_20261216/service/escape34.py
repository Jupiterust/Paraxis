from base import *
import sys
sys.path.insert(0,'..')
import baseL as parent
from scipy.spatial import ConvexHull
d=parent.sims()
K=[k for k in d if k[0] in 'ABCDHS']
a={k:mdl(d[k])for k in K}
xy={k:np.array(g.mesh(d[k])).reshape(-1,3) for k in K}
def hull(points):
 m=ConvexHull(points);return mdlraw(points[m.simplices])
def mdlraw(pts):return fmodel(pts.reshape(-1,3))
rows=[]
for s,t in scenes.items():
 arm={}
 for side in 'LR':
  for k,v in parent.poses(t,side,d).items():
   if k in K:
    p=parent.pts(xy[k],v);arm[side+'_'+k]=(p.min(0),p.max(0),obj(a[k],v))
 lo=np.stack([x[0] for x in arm.values()]);hi=np.stack([x[1] for x in arm.values()])
 for name,v in T.items():
  if name[1]not in '34':continue
  h=v[1,1];Y=v[1,3]
  # convex hull of plate mesh through trajectory, plus 0.10 diamond on XZ 
  p0=parent.pts(np.array(g.mesh(plate)).reshape(-1,3),v)
  p0=p0[ConvexHull(p0).vertices]
  p0=np.vstack([p0+[x,0,z]for x in [-.10,.10]for z in [-.10,.10]])
  p=p0-[0,6.4*h,0]
  for ang in [-1,90]:
   w=np.vstack((p,p0 if ang<0 else p+np.array([125*cos(radians(ang)),0,125*sin(radians(ang))])))
   mn,mx=w.min(0),w.max(0)
   r=np.linalg.norm(np.maximum(np.maximum(mn-hi,lo-mx),0),axis=1)
   b=obj(hull(w),np.eye(4));gap1=1e5
   for ix in np.argsort(r):
    if r[ix]>=gap1:break
    p1=list(arm)[ix]
    gap2=gap(b,arm[p1][2])[0]
    if gap2<gap1:gap1=gap2;nearest=p1
   rows.append(dict(scene=s,motor=name,angle=ang,arm=nearest,mesh=gap1))
  best=max(rows[-2:],key=lambda x:x['mesh'])
  if s=='E0':print(s,name,'ax',rows[-2],best,flush=True)
write('escape34',rows)
