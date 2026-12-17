from kit import *
from scipy.spatial.transform import Rotation
P=json.load(open('../arm/mount.json'))
d=Path('E:/Paraxis/M4LR6_20261216')
orig=dict(zip([r['id']for r in readcsv(d/'L06M_E0.csv')],get(d/'L06M_E0.step'),strict=True))
v={**orig,**dict(zip([r['id']for r in readcsv('J7.csv')],get('J7.step'),strict=True))}
for j in (2,3):
 v['LAC'+str(j)]=get('../arm/LAC'+str(j)+'.step')[0]
 v['RAC'+str(j)]=g.tx(v['LAC'+str(j)],xf(np.eye(3),[0,250,0]))
for side in 'L':
 for group in 'CD':
  k=side+group
  M=np.array(P[group+'2']);a=M[:3,0];o=M[:3,3]
  fixed=obj(fmodel(g.mesh(v[side+'A'+group+'2'])),np.eye(4));mm={j:fmodel(g.mesh(v[k+'_half'+str(j)]))for j in (1,2)}
  for theta in range(-90,90,10):
   R=Rotation.from_rotvec(a*theta*np.pi/180).as_matrix()
   print(k,theta,*[round(min(gap(obj(mm[j],xf(R,o-R@o+f*s*R[:,1])),fixed)[0] for s in np.linspace(0,24,121)),4)for j,f in [(1,1),(2,-1)]],flush=True)
