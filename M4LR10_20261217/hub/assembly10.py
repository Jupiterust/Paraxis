from hub10 import *
from scipy.spatial.transform import Rotation
v={**loadold(),**loadpair('J10')}
v['LAC2']=get('../arm/LRC2.step')[0]
v['RAC2']=g.tx(v['LAC2'],xf(np.eye(3),[0,250,0]))
rows=[]
for side in 'LR':
 for group in 'CD':
  k=side+group+'_';o,a,T=frame(side,group)
  arm=side+'A'+group
  names=[k+j for j in ['half1','half2','monobloc','b2','b3','thrust','thrust2']]+[arm+'2',arm+'3']
  tmp={**v}
  q=g.cut(v[k+'monobloc'],g.tx(g.ring(8.5,6.99,63.95,1.0),T))
  q=g.union(q,g.tx(g.ring(7,6,62.74,2.45),T))
  tmp[k+'monobloc']=simple(q)
  h=80.58 if side=='L' else 80.05
  for j in range(2):
   name=k+'wide'+str(j+1)
   tmp[name]=g.tx(band(h,j,10.70),T)
   names.append(name)
  mesh={i:fmodel(g.mesh(tmp[i]))for i in names}
  def scan(part,fixed,b,stroke,mode):
   for f in fixed:
    p=obj(mesh[f],np.eye(4));ds=[]
    for u in np.linspace(0,stroke,101):ds.append(gap(obj(mesh[part],xf(np.eye(3),u*b)),p)[0])
    rows.append(dict(mode=mode,part=part,fixed=f,step=stroke/100,minimum=min(ds),s0=stroke*np.argmin(ds)/100))
  for i in [arm+'2',k+'b2']:scan(i,[k+'monobloc'],-a,35,'outer')
  R=Rotation.from_rotvec(-a*np.deg2rad(50)).as_matrix()
  for j,f in [(1,1),(2,-1)]:
   part=k+'half'+str(j)
   for fixed in [arm+'2',k+'b2',k+'monobloc']:
    p=obj(mesh[fixed],np.eye(4))
    for mode in ('radial','rotation'):
     ds=[]
     for u in np.linspace(0,1,121):
      B=R if mode=='radial' else Rotation.from_rotvec(-a*u*np.deg2rad(50)).as_matrix()
      t=o-B@o+(f*24*u*B[:,1] if mode=='radial' else 0)
      ds.append(gap(obj(mesh[part],xf(B,t)),p)[0])
     rows.append(dict(mode=mode,part=part,fixed=fixed,step=(24 if mode=='radial' else 50)/120,minimum=min(ds),s0=(24 if mode=='radial' else 50)*np.argmin(ds)/120))
  fix=[arm+'2',k+'b2',k+'half1',k+'half2',k+'monobloc']
  scan(k+'wide2',fix,-a,21,'first_expanded')
  scan(k+'wide1',fix+[k+'thrust2'],-a,21,'next_expanded')
  for i in [arm+'3',k+'b3']:scan(i,fix+[k+'thrust2',k+'thrust'],-a,20,'inner')
  out10('assembly10.csv',rows)
print(len(rows),min(rows,key=lambda x:x['minimum']))
for t in rows:
 if t['minimum']<0:print(t)

