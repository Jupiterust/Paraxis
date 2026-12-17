"""M4-L19 half-annulus static normal contact. N, mm, MPa. No friction. Small strain."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as la
import csv,hashlib,sys,time
from math import asin,pi
from itertools import product
src=Path('E:/Paraxis/M4LR18_20261217')
for k in ['build18.py','ring/lip.csv','ring/access.csv','J18C_fitted.step']:
 h=hashlib.sha256((src/k).read_bytes()).hexdigest().upper()
 assert h+'  '+k in (src/'SHA256.txt').read_text()
off=np.array(list(product([0,1],repeat=3)))
s=off*2-1
E=210000.;nu=.30;mu=E/2/(1+nu);lam=2*mu*nu/(1-2*nu)
rules=np.array(list(product([-1.,1.],repeat=3)))/np.sqrt(3)
def grad(coords,p):
 a=(1+p*s)
 g=np.column_stack([s[:,k]*a[:,(k+1)%3]*a[:,(k+2)%3] for k in range(3)])/8.
 J=coords.transpose(0,2,1)@g;dv=np.linalg.det(J)
 assert dv.min()>0
 return g@np.linalg.inv(J),dv
def mesh(level,gap,outer,trim):
 # half symmetry from +x through +y to -x
 a0=asin(.5*gap/4.285)
 n=[0,23,38,54,70][level];m=round(n*a0/pi)
 th=np.r_[np.linspace(0,a0,m+1)[:-1],np.linspace(a0,pi,n-m+1)]
 def line(r):return np.r_[tuple(np.linspace(x,y,n+1)[:-1] for (x,n),(y,_) in zip(r,r[1:]))+(r[-1][0],)]
 l=level;step=lambda x:max(1,round(x*l))
 if trim: lip=[(4.285,1),(4.325,l),(4.46,1)]
 else:lip=[(4.285,l)]
 toe=[(4.60,l),(5.18,l),(outer,l)]
 neck=[(3.50,l)]
 ra=[line(toe+[(6.40,0)]),line(lip+[(4.50,1)]+toe[:-1]+[(outer,0)]),line(neck+lip+[(4.50,0)])]
 iz=[(4.67,2*l),(5.64,0)]
 za=[line([(3.52,step(1.5)),(4.32,l),(4.67,0)]),line(iz),line([(4.54,1)]+iz[:-1]+[(5.64,step(1.5)),(6.44,0)])]
 nodes=[];ele=[];parts=[];fix=[];idx=[]
 for part,(r,z) in enumerate(zip(ra,za)):
  R,H,Z=np.meshgrid(r,th,z,indexing='ij')
  X=np.stack([R*np.cos(H),R*np.sin(H),Z],axis=-1)
  u=(R[:-1,:-1,:-1]+R[1:,1:,1:])/2;w=(Z[:-1,:-1,:-1]+Z[1:,1:,1:])/2
  mask=[(u>5.18)|(w>4.32),H[:-1,:-1,:-1]>=a0,(u<4.285)|(w>5.64)][part]
  loc=np.argwhere(mask)[:,None,:]+off
  I=np.full(R.shape,-1,dtype=int)
  used=np.zeros_like(R,bool);used[tuple(loc.transpose(2,0,1))]=True
  I[used]=np.arange(used.sum())+len(nodes)
  nodes.extend(X[used]);idx.append(I)
  ele.extend(I[tuple(loc.transpose(2,0,1))]);parts.extend([part]*len(loc))
  f=np.zeros_like(X,dtype=bool);f[:,[0,-1],:,1]=True
  if part==2:f[:,:,0,:]=True
  else:f[-1,-1,-1,0]=True # remove x rigid mode only, checked for radial contact below
  fix.extend(f[used])
 X=np.array(nodes);fix=np.array(fix);ele=np.array(ele);parts=np.array(parts)
 # oriented nodal surface quadrature, row lump bilinear pressure on planar facets
 def face(idx):
  assert np.min(idx)>=0
  r=idx[:-1,:-1].ravel();b=idx[1:,:-1].ravel();q=idx[1:,1:].ravel();v=idx[:-1,1:].ravel()
  Y=X[np.column_stack([r,b,q,v])];a=np.zeros((len(r),4))
  for t,u in product([1/np.sqrt(3),-1/np.sqrt(3)],repeat=2):
   d=Y.transpose(0,2,1)@np.array([[-1+u,-1+t],[1-u,-1-t],[1+u,1+t],[-1-u,1-t]])/4
   a+=np.linalg.norm(np.cross(d[:,:,0],d[:,:,1]),axis=1)[:,None]*np.array([(1-t)*(1-u),(1+t)*(1-u),(1+t)*(1+u),(1-t)*(1+u)])/4
  return np.bincount(np.column_stack([r,b,q,v]).ravel(),a.ravel(),minlength=len(X))[idx]
 T=idx[0][ra[0]>=5.18,:,0];q0=face(T)
 pairs=[];types=[];A=[];normal=[]
 def connect(i,j,k):
  assert np.allclose(X[i],X[j])
  pairs.extend(zip(i.ravel(),j.ravel()));types.extend([k]*i.size);A.extend(face(i).ravel())
  V=np.zeros((i.size,3));V[:,2]=1
  if k==2:V[:,:2]=X[i.ravel(),:2]/4.285;V[:,2]=0
  normal.extend(V)
 connect(idx[0][ra[0]<=outer,m:,-1],idx[1][ra[1]>=4.60,m:,0],0)
 lo,hi=(4.325,4.46)if trim else(4.285,4.50)
 connect(idx[1][(ra[1]>=lo)&(ra[1]<=hi),m:,-1],idx[2][(ra[2]>=lo)&(ra[2]<=hi),m:,2*l+1],1)
 connect(idx[2][l,m:,1:2*l+2],idx[1][0,m:,:],2)
 return X,ele,parts,fix,np.array(pairs),np.array(types),np.array(A),np.array(normal),T,q0
def assemble(X,ele):
 n=X.size;dof=(ele[:,:,None]*3+np.arange(3)).reshape(-1,24)
 K=sp.csr_matrix((n,n));vol=[]
 for start in range(0,len(ele),1800):
  ii=dof[start:start+1800];Y=X[ele[start:start+1800]];H=np.zeros((len(Y),24,24));v=0
  for p in rules:
   G,dv=grad(Y,p);v=v+dv
   B=G.reshape(len(Y),24,1)
   q=B@B.transpose(0,2,1)
   h=lam*q+mu*q.reshape(-1,8,3,8,3).swapaxes(2,4).reshape(-1,24,24)
   prod=mu*(G@G.transpose(0,2,1))
   for d in range(3):h[:,d::3,d::3]+=prod
   H+=dv[:,None,None]*h
  vol.extend(v)
  K+=sp.coo_matrix((H.ravel(),(np.repeat(ii,24,axis=1).ravel(),np.tile(ii,(1,24)).ravel())),shape=(n,n)).tocsr()
 return K,np.array(vol)
def solve(level,gap=4,outer=5.535,trim=1,kc=2e5,bias=.0,tag='',radial=True):
 X,ele,part,fix,pair,typ,A,normal,T,q0=mesh(level,gap,outer,trim)
 K,V=assemble(X,ele);nd=X.size
 F=np.zeros_like(X);P=703.
 w=q0*(1+bias*X[T][:,:,0]/np.linalg.norm(X[T][:,:,:2],axis=2))
 F[T,2]=w*.5*P/w.sum()
 B=sp.coo_matrix((np.concatenate([normal,-normal],axis=1).ravel(),(np.repeat(np.arange(len(A)),6),(pair[:,:,None]*3+np.arange(3)).ravel())),shape=(len(A),nd)).tocsr()
 B.eliminate_zeros()
 # remove artificial x anchor of the ring when radial contact can restrain it
 if radial:
  ii=np.unique(ele[part==1]);fix[ii,0]=False
 free=~fix.ravel()
 active=typ<3 if radial else typ<2
 km=K[free,:][:,free].tocsc();b=B[:,free]
 u=np.zeros(nd)
 for it in range(40):
  H=km+b.T@sp.diags(active*kc*A)@b
  u[free]=la.spsolve(H,F.ravel()[free],permc_spec='MMD_AT_PLUS_A')
  d=B@u;new=(d>0)&((typ!=2)|radial)
  if np.array_equal(active,new):break
  active=new
 else:raise ValueError('active')
 fc=kc*A*np.clip(d,0,None)*active
 R=(K@u+B.T@fc-F.ravel()).reshape(-1,3)
 res=max(abs(R[~fix]));R[~fix]=0
 U=u.reshape(-1,3);balance=F+R
 force=abs(balance.sum(0)).max();moment=abs(np.cross(X,balance).sum(0)).max()
 work=F.ravel()@u
 energy=abs(work-u@(K@u)-fc@d)
 assert max(res,force,moment,energy)<1e-5
 if tag:np.savez_compressed(tag,X=X,U=U,F=F,R=R,ele=ele,part=part,pair=pair,type=typ,A=A,normal=normal,kc=kc,fc=fc,fix=fix,V=V,E=E,nu=nu,sign=s,radial=radial)
 z=X[ele].mean(1);rho=np.linalg.norm(X[ele,:2],axis=2).mean(1)
 Y=X[ele];G,_=grad(Y,np.zeros(3));L=U[ele].transpose(0,2,1)@G
 sig=mu*(L+L.transpose(0,2,1))+np.eye(3)*lam*np.trace(L,axis1=1,axis2=2)[:,None,None]
 dev=sig-np.eye(3)*np.trace(sig,axis1=1,axis2=2)[:,None,None]/3
 vm=np.sqrt(1.5*(dev**2).sum((1,2)))
 row=dict(level=level,gap=gap,outer=outer,trim=trim,k=kc,bias=bias,radial=radial,n=len(X),ne=len(ele),iter=it+1,res=res,force=force,moment=moment,energy=energy,work=work,disp=work*2/P*1000,x=X[:,0]@F[:,2]*2/P)
 for i,key in enumerate(['toe','ring','lip']):
  j=typ==i
  row[key+'Force']=fc[j].sum()*2
  row[key+'Active']=A[j&active].sum()/A[j].sum()
  row[key+'Pmax']=max(fc[j]/A[j]);row[key+'Gap']=max(0,-min(d[j]))*1000
  row[key+'Pen']=max(d[j])*1000
  row[key+'Mx']=2*fc[j]@X[pair[j,0],0]
  if i!=2:
   assert abs(row[key+'Force']-P)<1e-5 and abs(row[key+'Mx']-P*row['x'])<1e-4
 for key,j in zip(('web','clip','flange','toe','lip'),(part==0,part==1,part==2,(part==0)&(rho<5.18)&(z[:,2]>4.32),(part==2)&(rho>4.285)&(z[:,2]>5.64))):
  row[key+'Max']=max(vm[j]);row[key+'RMS']=np.sqrt(np.average(vm[j]**2,weights=V[j]))
 print(level,tag,bias,it+1,len(X),np.round([row[k] for k in ['disp','toeMax','clipMax','lipMax','ringPmax','lipPen','lipForce']],3),flush=True)
 return row
if __name__=='__main__':
 solve(int(sys.argv[1]),bias=float(sys.argv[2]),tag='demo')

