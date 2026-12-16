"""Complement to joint/coupled. Both x displacements in mm, two in-plane slopes in rad.
1D normal contacts. Positive axial demand = pull, negative = shoulder compression."""
import csv,math,numpy as np
from pathlib import Path
from itertools import product
p=Path(__file__).parent
def read(k):return list(csv.DictReader((p/k).open(encoding='utf-8-sig')))

def run(data,N,ks,tol):
 x=lambda k:np.array([float(r[k]) for r in data])
 count=len(data)
 M=x('M');a=6.25;b=x('b')
 G=np.zeros((count,7,4))
 G[:,0,0]=G[:,1,0]=G[:,2,1]=G[:,3,1]=G[:,5:,0]=G[:,5:,1]=1.
 G[:,0,2]=a;G[:,1,2]=-a;G[:,2,3]=b;G[:,3,3]=-b
 G[:,4,2:]=1.;G[:,5,2:]=-7.;G[:,6,2:]=7.
 K=np.array([x('wall_k')]*2+[x('core_k')]*2+[x('band_k')*x('span')**2/2]+[np.full(count,ks)]*2).T
 g=np.array([x('wall_c')]*2+[x('core_c')]*2+[x('gap')/x('span')]+[np.zeros(count)]*2).T
 bias=np.zeros_like(g);bias[:,0]=x('lead')/2;bias[:,1]=-bias[:,0];bias[:,5:]=tol
 rhs=np.array([np.asarray(N)]*2+[M]*2).T
 ans=np.full((count,4),np.nan)
 for mask in product((1,0,-1),repeat=5):
  if mask[4]==-1:continue
  for contacts in [(0,0),(-1,0),(0,-1),(-1,-1)]:
   sig=np.array(mask+contacts)
   ids=np.flatnonzero(np.isnan(ans[:,0]))
   if not len(ids):break
   B=G[ids]
   H=B.transpose(0,2,1)*(K[ids]*abs(sig))[:,None,:]
   J=H@B
   y=rhs[ids]+(H@(bias[ids]+sig*g[ids])[:,:,None]).squeeze(-1)
   good=np.linalg.det(J)>1e6
   if not good.any():continue
   ids=ids[good]
   v=np.linalg.solve(J[good],y[good,:,None]).squeeze(-1)
   u=(G[ids]@v[:,:,None]).squeeze(-1)-bias[ids]
   err=np.where(sig==0,abs(u)-g[ids],g[ids]-sig*u)
   err[:,5:]=np.where(sig[5:]==0,-u[:,5:],u[:,5:])
   ok=err.max(axis=1)<1e-10
   ans[ids[ok]]=v[ok]
 assert np.isfinite(ans).all(),(N,ks,tol,np.sum(np.isnan(ans[:,0])))
 u=(G@ans[:,:,None]).squeeze(-1)-bias
 f=K*np.sign(u)*np.maximum(0,abs(u)-g)
 f[:,5:]=K[:,5:]*np.minimum(0,u[:,5:])
 err=np.max(abs((G.transpose(0,2,1)@f[:,:,None]).squeeze(-1)-rhs),axis=1)
 assert max(err)<1e-5
 out=[]
 for i,r in enumerate(data):
  v,w,t,h,m,c,e=f[i];angle=ans[i,2]+ans[i,3]
  stress=max(abs(v),abs(w))*(a-b[i])*32/(math.pi*2.997**3)
  out.append(dict(row0=i,N=N[i],M=M[i],ks=ks,tol=tol,pull=ans[i,0]+ans[i,1]+tol,tilt_deg=math.degrees(angle),edge=u[i,5],wallA=v,wallB=w,coreA=t,coreB=h,band=m,shoulderA=-c,shoulderB=-e,stop_Nmm=a*(v-w),stop_MPa=stress,residual=err[i]))
 return out
