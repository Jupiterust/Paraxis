from auditCAD import *
from scipy.spatial import ConvexHull
def hull(a):
 q=ConvexHull(a);return fmodel(a[q.simplices].reshape(-1,3))
from itertools import combinations
d=sims()
groups={};fixed0={}
for s in 'LR':
 for k,t in poses(ref,s,d).items():
  if k[0]=='R':continue
  X=pts(np.array(g.mesh(d[k])).reshape(-1,3),t)
  groups[s+k]=X
  if k[0]in 'MW':fixed0[s+k]=X
for k,t in A.items():
 for i,v in enumerate(local[16:]):groups[k+'head'+str(i)]=pts(np.array(g.mesh(v)).reshape(-1,3),t)
for tag in ['B','']:
 f=readframe(tag)
 x=dict(groups)
 for k,q in f.items():
  if k.startswith('seat'):x[k[4:]]=np.array(g.mesh(q)).reshape(-1,3)
 rows=[]
 for angle in angles:
  T=orient(angle)
  for k,X in x.items():
   W=X@T[:3,:3]
   inside=W[(abs(W[:,2])<=13.1)]
   sep=61-inside[:,0].max() if len(inside) else None
   # Exact convex sweep of the outside rectangle, ignores tube cavity. Whole object bound via AABB in local coordinates.
   if len(k)==2:continue
   if W[:,0].max()<60.95 or W[:,2].min()>13.1 or W[:,2].max()<-13.1:continue
   obj1=obj(fmodel(W),np.eye(4))
   sweep=np.array(g.mesh(g.block(61,-254,-13,70,508,26))).reshape(-1,3)
   near=gap(obj1,obj(fmodel(sweep),np.eye(4)))[0]
   rows.append(dict(k=k,deg=angle,d=near,contain=int(((W[:,0]>61)&(W[:,0]<131)&(abs(W[:,2])<13)).any())))
 for k,q in f.items():
  if k.startswith('seat'):
   X=x[k[4:]]
   for angle in angles:
    W=X@orient(angle)[:3,:3]
    assert W[:,0].max()<61.001
 print(tag,len(rows),sorted(rows,key=lambda v:v['d'])[:2],flush=True)
 if rows:out10(tag+'exit.csv',rows)
 # For central modules find extreme Y inside withdrawal slab
 for k in ('L3','R4'):
  T=A[k]
  own=pts(x[k],np.linalg.inv(T))
  depth=-own[:,1];print('depth',k,depth.min(),depth.max())
  opposite=np.concatenate([X for name,X in x.items()if name[0]!=k[0]])
  delta=(pts(opposite,np.linalg.inv(T))[:,1]*-1).min()
  print('opposite depth',delta,'clear after separation12 and withdrawal',delta+12-depth.max()-6.4)
 print('whole',np.min(np.concatenate(list(x.values())),0),np.max(np.concatenate(list(x.values())),0))
