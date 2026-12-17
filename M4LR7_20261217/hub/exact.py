from kit import *
from scipy.spatial.transform import Rotation
P=json.load(open('../arm/mount.json'))
d=Path('E:/Paraxis/M4LR6_20261216')
orig=dict(zip([r['id']for r in readcsv(d/'L06M_E0.csv')],get(d/'L06M_E0.step'),strict=True))
v={**orig,**dict(zip([r['id']for r in readcsv('J7.csv')],get('J7.step'),strict=True))}
for j in (2,3):
 v['LAC'+str(j)]=get('../arm/LAC'+str(j)+'.step')[0]
 v['RAC'+str(j)]=g.tx(v['LAC'+str(j)],xf(np.eye(3),[0,250,0]))
r=[]
for arm in ['A','B']:
 for j in (2,3):
  v['LAC'+str(j)]=get('../arm/L'+arm+'C'+str(j)+'.step')[0]
  v['RAC'+str(j)]=g.tx(v['LAC'+str(j)],xf(np.eye(3),[0,250,0]))
 for k in ['LC','RC','LD','RD']:
  i=k[0]+'A'+k[1]+'2';M=np.array(P[k[1]+'2']);a=M[:3,0];o=M[:3,3]+np.array([0,250 if k[0]=='R'else 0,0])
  for theta in (0,-50):
   R=Rotation.from_rotvec(a*theta*np.pi/180).as_matrix()
   for d0 in (3.6,5.0,7.0,10.0,15.,20.):
    q=g.tx(v[k+'_half1'],xf(R,o-R@o+d0*R[:,1]))
    r.append(dict(arm=arm,k=k,theta=theta,d=d0,common=common6(q,v[i]),gap=g.dist(q,v[i])))
out10('exact.csv',r)
for t in (0,-50):
 print(t,max(x['common']for x in r if x['theta']==t),min(x['gap']for x in r if x['theta']==t))
