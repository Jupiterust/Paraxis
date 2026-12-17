"""Planar sector of one wall flattened onto pin-normal (t,y), thickness by cylinder intersections. N, mm."""
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from hub.joint14 import write
def shell(tag,c,r,n,m,half,tail,save):
 # square mapped rays from circle to rectangular patch. front fixed at t=1.50
 y=np.linspace(-half,half,n+1)
 z=np.linspace(1.5,5,n+1)
 rim=np.vstack((np.c_[y,y*0+1.5],np.c_[z*0+half,z],np.c_[y[::-1],y*0+5],np.c_[z*0-half,z[::-1]])).reshape(4,n+1,2)[:,:-1].reshape(-1,2)
 length=np.linalg.norm(rim-[0,c],axis=1)
 u=(rim-[0,c])/length[:,None]
 R=.82+(length-.82)*(np.linspace(0,1,m+1)[:,None]**1.25)
 X=(u[None]*R[:,:,None]+[0,c]).reshape(-1,2)
 a=np.arange(m*4*n);b=np.where(a%(4*n)==4*n-1,a-4*n+1,a+1)
 tri=np.vstack([np.c_[a,a+4*n,b+4*n],np.c_[a,b+4*n,b]])
 q=X[tri];center=q.mean(axis=1)
 Y,t=center.T
 radius=np.hypot(Y,t-c)
 outside=np.sqrt(7.6**2-Y**2)
 if tail:outside=np.where(radius<.95,7.5,np.where(radius<1.26,7.97,outside))
 inside=np.sqrt(np.where(t>=2.35,r,np.where(t>=2.05,5.58,5.51))**2-Y**2)
 thick=outside-inside
 mats=np.concatenate([np.ones(q.shape[:2]+(1,)),q],axis=2)
 vol=thick*np.linalg.det(mats)/2;assert vol.min()>0
 inv=np.linalg.inv(mats)
 B=np.zeros((len(tri),3,6))
 B[:,0,::2]=B[:,2,1::2]=inv[:,1,:]
 B[:,1,1::2]=B[:,2,::2]=inv[:,2,:]
 D=210000/.91*np.array([[1,.3,0],[.3,1,0],[0,0,.35]])
 K=(B.transpose(0,2,1)@D@B)*vol[:,None,None]
 dof=(2*tri[:,:,None]+[0,1]).reshape(-1,6)
 i,j=np.broadcast_arrays(dof[:,:,None],dof[:,None,:])
 A=coo_matrix((K.ravel(),(i.ravel(),j.ravel())),shape=(X.size,X.size)).tocsc()
 free=np.repeat(X[:,1]>1.500001,2)
 lu=splu(A[free][:,free]);out=[]
 for sign,expo in [(-1,1),(-1,6),(1,1)]:
  # prescribed radial bearing traction per arc length. resultant along t exactly 100 N
  w=.5*np.linalg.norm(np.roll(X[:4*n],1,axis=0)-np.roll(X[:4*n],-1,axis=0),axis=1)
  p=w*np.maximum(0,sign*u[:,1])**expo
  load=np.zeros_like(X);load[:4*n]=u*(p*100/abs(p@u[:,1]))[:,None]
  assert abs(load.sum(0)[0])<1e-8
  v=np.zeros(X.size);v[free]=lu.solve(load.ravel()[free])
  R=(A@v-load.ravel()).reshape(-1,2)
  res=max(abs(R.sum(0)+load.sum(0)))
  energy=abs(load.ravel()@v-np.sum((v[dof][:,None,:]@K@v[dof][:,:,None])))
  assert res<1e-6 and energy<1e-8
  stress=(D@B@v[dof][:,:,None])[:,:,0]
  x,y,z=stress.T;eq=np.sqrt(x*x-x*y+y*y+3*z*z)
  near=(radius<1.15)
  front=(abs(Y)<.40)&(t>2.35)&(t<c-.82)
  def rms(mask):return np.sqrt(np.average(eq[mask]**2,weights=vol[mask]))
  out.append(dict(tag=tag,n=n,m=m,half=half,tail=tail,sign=sign,expo=expo,wallMax=eq[near].max(),wallRMS=rms(near),webRMS=rms(front),err=res,energy=energy))
  if save and sign==-1 and expo==1:np.savez_compressed(f'wall_{tag}_{tail}',X=X,tri=tri,U=v,F=load,R=R,stress=stress,vol=vol)
 return out
if __name__=='__main__':
 rows=[]
 for tag,c,r in [('D35',3.4,5.2),('P',3.45,5.20),('T',3.45,5.17),('H',3.55,5.17)]:
  for tail in [0,1]:
   for n,m,w in [(32,24,3),(56,42,3),(84,64,3),(56,42,2.4)]:
    rows+=shell(tag,c,r,n,m,w,tail,n==84 and tag in ['D35','T'])
  print(tag,flush=True)
 write('wall',rows)
