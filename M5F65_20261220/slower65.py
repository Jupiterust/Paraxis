from physics import *
import mmap,json
p=base/'joint';old=root/'M5F64_20261220/drive'
r0=d['R'];a=root/'M5F45_20261219/S/H2';A=np.load(a/'loaded.npy')[0,d['index']]
loc=np.einsum('nji,nj->ni',A[:,:,:3],np.load(a/'next2.npz')['center'][0]-A[:,:,3])
f=(root/'M5F35_20261219/G35.html').open('rb');html=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
cur=html.find(b'db9=')
vals=[]
for uid in ['DS003','DS004']:
 pos=html.find(('"uid":"'+uid+'"').encode(),cur)
 obj=json.loads(html[html.rfind(b'{"route"',0,pos):html.find(b'},{"route"',pos)+1])
 P=np.array([obj['direct'][r['anchor']]for r in rows(root/'M5F39_20261219/groups.csv')]).reshape(-1,3,4)
 vals.append(((P[:,:,:3]@loc[...,None])[...,0]+P[:,:,3],P[:,:,:3]@r0.transpose(0,2,1),np.deg2rad(obj['ang'])))
(X,R,Q),(X1,R1,Q1)=vals;v=Rotation.from_matrix(R1@R.transpose(0,2,1)).as_rotvec()
def get(m,n):
 u=10/13+np.arange(-1,2)/m;h=u**3*(10-15*u+6*u*u)
 x=X+h[:,None,None]*(X1-X)
 r=Rotation.from_rotvec((h[:,None,None]*v).reshape(-1,3)).as_matrix().reshape(3,45,3,3)@R
 q=Q+h[:,None]*(Q1-Q);I=r@Ib@r.swapaxes(-2,-1)
 H=np.einsum('ngij,ngj->ngi',.5*(I[:-1]+I[1:]),np.diff(h)[:,None,None]*v*100)
 H[:,S]+=np.diff(q[:,cols],axis=0)[...,None]*100*1.1*JR*n*(.5*(r[1:,S]+r[:-1,S])@axis)
 F=10*mass[:,None]*(x[2]-2*x[1]+x[0]);B=(H[1]-H[0])*1.e5
 return F,B,np.diff(q,axis=0,n=2)[0]*10000
t=dict(np.load(p/'D_in.npz'))
for m,label,seed in [(13,'reference','E09'),(26,'H','D04'),(39,'I','D02')]:
 for j in t['ids']:
  n=17 if j<243 else 19;F,B,alpha=get(m,n);z=np.load(p/f'{seed}/{j}.npz')
  if m==13:
   e=abs(t['input'][j,:270]-np.r_[F.ravel(),B.ravel()]).max();print(e);assert e<1e-6
   continue
  t['input'][j]=np.r_[F.ravel(),B.ravel(),(B+np.cross(z['center']-z['cg'],F)).sum(0)]
  for k in ('x','b'):t[k][j]=z[k]
 if m>13:np.savez(p/(label+'_in.npz'),**t,alpha=alpha)

