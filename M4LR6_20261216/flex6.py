from sweep6 import *
import hashlib
src=root/'M4K2_20261216'
assert hashlib.sha256((src/'final_profile.json').read_bytes()).hexdigest().upper()==next(t.split('  ')[0]for t in (src/'SHA256.txt').read_text().splitlines()if t.endswith('  final_profile.json'))
tables=json.loads((src/'final_profile.json').read_bytes())
@lru_cache(None)
def arms(pose,mirror):
 r=model(pose,mirror)[-1]
 L=[xyz(t,'u')for t in axes if t['pose']==pose]
 A=[]
 for m in range(8):
  u=Y@L[perm[m]]if mirror else L[m]
  x=r[m//2];y=unit(u-x*(x@u));z=np.cross(x,y)
  T=block_diag(*[np.stack([x,y,z])]*2)
  data=tables[('G2_' if m%4>=2 else '')+'L'+str(2+m%2)]
  H=np.zeros((6,6));O=np.r_[0,-125 if m<4 else 125,0]
  for p,q in zip(data,data[1:]):
   dl=np.linalg.norm(np.subtract(p[:2],q[:2]))
   for t in (-1,1):
    yy,xx,b,h=np.array(p)+np.subtract(q,p)*(.5+t/np.sqrt(12))
    lo,hi=sorted([b,h]);Jt=hi*lo**3*(1/3-.21*lo/hi*(1-lo**4/(12*hi**4)))
    R=T@shift(P[m]-O-xx*x-yy*y).T
    A0=b*h
    h0=np.diag([2.66/.85/A0,1/A0,2.66/.85/A0,12/b/h**3,2.66/Jt,12/h/b**3])
    H+=R.T@h0@R*dl/2/69000
  A.append(H)
 return block_diag(*A)
if __name__=="__main__":
 rows=[]
 for m in (12,15,14,6):
  for beta in (0,.25,1):
   for drag in [0,15]:
    for pose,i,j in poses:
     for mir in [0,1]:
      b=base();D=arms(pose,mir)*beta
      for name in (['stock','near','outer','four','all']if m==12 and beta==1 else ['stock']):
       S=b[0]+plate(P3[name])+D
       a=run(S,pose,mir,m,drag=[drag]*4)
       if name=='stock':e0=a['tip']
       y,ps=detail(b,a,m)
       aa=D@a['f']
       work=np.sum(aa*a['f'],axis=0)
       assert work.min()>-1e-8
       rows.append(dict(mask=m,scale=beta,drag=drag,pose=pose,flip=mir,board=name,**y,de=norm(a['tip']-e0).max(),L3=ps[2]['F'],L4=ps[3]['F'],W=work.max()))
 wr('flex',rows)
 for m in [12,15,14,6]:
  for beta in [0,.25,1]:
   for drag in [0,15]:
    t=[s for s in rows if s['mask']==m and s['scale']==beta and s['drag']==drag and s['board']=='stock']
    print(m,beta,drag,*[round(max(s[k]for s in t),4)for k in ['E','F','groove','T','slide']],round(min(x['spare']for x in t),4),sum(x['hit']for x in t))
 