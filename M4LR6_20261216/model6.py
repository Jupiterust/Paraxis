import os
from pathlib import Path
prev5=Path('E:/Paraxis/M4LR5_20261216')
here=Path.cwd()
try:
 os.chdir(prev5)
 from float5 import *
finally:os.chdir(here)
# For the synthetic reflection exchange arms 1<->2,3<->4 and sides.
perm=[5,4,7,6,1,0,3,2]
Y=np.diag([1.,-1.,1.])
J=np.kron(np.eye(8)[perm],block_diag(Y,-Y))
U=np.eye(4)[[2,3,0,1]]
assert abs((Y@P.T).T-P[perm]).max()<1e-9
@lru_cache(None)
def base(h=1.85,kn=1e5,kt=1e4,seat=''):
 try:
  os.chdir(prev5)
  return support(seat,h,kn,kt)
 finally:os.chdir(here)
@lru_cache(None)
def model(pose,mirror):
 i,j=next((i,j)for p,i,j in poses if p==pose)
 B,_,r,*_=geometry(pose)
 Z=np.einsum('ij,ijk->ik',r,B.reshape(4,3,48))
 ix=np.arange(i,j,16);F=loads[:,ix+15]
 axial=np.einsum('ij,ijk->ik',r,F.reshape(4,2,6,-1)[:,:,:3].sum(1))
 A,T=kin(pose,(1,1,1,1));L=np.zeros((2,3,4))
 for s in [0,1]:
  c,b=r[2*s:2*s+2];C=c*381.2954252;D=b*150;n=unit(np.cross(c,b))
  t=unit(D-C);l=np.linalg.norm(D-C);x=(l*l+200.54955038**2-418.50420416**2)/(2*l)
  t0=x*t-np.sqrt(200.54955038**2-x*x)*np.cross(n,t)
  G=np.array([unit(t0),unit(C+t0-D),n])
  for m in [0,1]:
   dc,dd=(c,np.zeros(3))if not m else(np.zeros(3),b)
   dp=np.linalg.solve(G,[G[0]@dc,G[1]@dd,0])
   L[s,:,2*s+m]=dc+533.8577669/200.54955038*(dp-dc)
 # verify full switch of axial share and tip on original basis
 for k,bits in enumerate(product([0,1],repeat=4)):
  D0=1-np.array(bits);C0,t=kin(pose,bits)
  assert abs(F-Z.T@(D0[:,None]*axial)-loads[:,ix+k]).max()<4e-5
  assert abs((C0[8:]-A[8:])@null_space(A)).max()<1e-9
  assert abs((t-(T-L@(D0[:,None]*Z)))@null_space(A)).max()<1e-8
 if mirror:
  F=J@(F-Z.T@axial)
  T=Y@(T-L@Z)[::-1]@J
  L=Y@L[::-1]@U
  axial=U@axial;A=A@J;Z=-U@Z@J;r=U@r@Y
 return ix,F,axial,A,Z,T,L,r
def solve_contact(z0,D,F,g1,g2,drag,lo,hi):
 # Each side has two axial coordinates. Enumerate quadratic sectors and boundaries.
 count=len(F.T);z=np.empty_like(z0);q=np.empty_like(z);ok=np.zeros(count,bool)
 H=np.linalg.inv(D);eps=1e-8
 grid=[]
 for k in range(2):
  f=F[k];s=g1[k]+g2[k];t=np.where(f>0,g2[k]-g1[k]+lo[k],g1[k]-g2[k]-hi[k])
  x=np.stack([-s+0*f,np.minimum(0,t),np.maximum(0,t),s+0*f])
  sl=np.stack([np.minimum(f,0)-drag[k],np.where(t<0,np.maximum(f,0)-drag[k],np.minimum(f,0)+drag[k]),np.maximum(f,0)+drag[k]])
  # derivative of F*a: if F <0, a=min(g1,z+g2+hi); if F>0, a=max(-g1+lo,z-g2)
  grid.append((x,sl))
 for a,b in product([1,3,5,2,4,0,6],repeat=2):
  ids=np.flatnonzero(~ok)
  if not ids.size:break
  M=[];rhs=[]
  for k,j in enumerate((a,b)):
   x,l=grid[k];v=j//2
   if j%2:M.append(H[k]);rhs.append(H[k]@z0[:,ids]-l[v,ids])
   else:M.append(np.eye(2)[k]);rhs.append(x[v,ids])
  y=np.linalg.solve(M,rhs);p=H@(z0[:,ids]-y)
  chk=np.ones(len(ids),bool)
  for k,j in enumerate((a,b)):
   x,l=grid[k];v=j//2
   if j%2:chk&=(y[k]>=x[v,ids]-eps)&(y[k]<=x[v+1,ids]+eps)
   else:
    if v>0:chk&=p[k]>=l[v-1,ids]-eps
    if v<3:chk&=p[k]<=l[v,ids]+eps
  z[:,ids[chk]]=y[:,chk];q[:,ids[chk]]=p[:,chk];ok[ids[chk]]=True
 assert ok.all()
 return z,q
def run(S,pose,mirror,mask,loc=.05,free=.30,drag=(0.,0.,0.,0.),play=.02):
 ix,F,W,A,Z,T,L,r=model(pose,mirror)
 R=S-S@A.T@np.linalg.solve(A@S@A.T,A@S)
 D=Z@R@Z.T;assert abs(D[:2,2:]).max()<1e-9
 bits=np.array(list(map(int,format(mask,'04b'))))
 g1=bits*loc+(1-bits)*free;g2=bits*free+(1-bits)*loc
 lo=-play*(1-bits);hi=play*bits
 z0=Z@R@F
 z,q=[np.vstack(t)for t in zip(*[solve_contact(z0[j:j+2],D[j:j+2,j:j+2],W[j:j+2],g1[j:j+2],g2[j:j+2],drag[j:j+2],lo[j:j+2],hi[j:j+2])for j in [0,2]])]
 rhs=F-Z.T@q
 G=rhs-A.T@np.linalg.solve(A@S@A.T,A@S@rhs)
 u=S@G; a=np.where(W>0,np.maximum((lo-g1)[:,None],z-g2[:,None]),np.minimum(g1[:,None],z+(g2+hi)[:,None]))
 b=a-z;tip=T@u-L@a
 assert np.max(abs(A@u))<1e-8 and np.max(abs(Z@u-z))<1e-8
 assert np.max(a-g1[:,None])<1e-8 and np.min(b+g2[:,None])>-1e-8
 assert np.max(np.maximum(b-g2[:,None],lo[:,None])-np.minimum(a+g1[:,None],hi[:,None]))<1e-8
 return dict(ix=ix,u=u,f=G,a=a,b=b,q=q,W=W,z=z,tip=tip,r=r,spare=np.where(bits[:,None],np.minimum(b+free,free+np.minimum(hi[:,None],a+loc)-b),np.minimum(free-a,a+free-np.maximum(lo[:,None],b-loc))))
if __name__=='__main__':
 H=base()[0]+plate('')
 for pose,*_ in poses:
  for mirror,mask in product([0,1],[10,12,14,15]):
   d0=run(H,pose,mirror,mask)
   print(pose,mirror,mask,*[round(x,5)for x in [norm(d0['tip']).max(),abs(d0['z']).max(),d0['spare'].min(),norm(d0['f'].reshape(8,6,-1)[:,:3]).max()]])






