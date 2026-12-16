from pathlib import Path
import numpy as np,csv,hashlib,json
from math import pi,sqrt
p=Path('E:/Paraxis')
src={}
for d,h,items in [('M4K2_20261216','CC7AF9A2F3CFDF45E8106922A446D1E6D81CDDC50E9A1B78B1FF38DA9A35B27D',['return_dp.csv','dogs/cad.py','return_dp.py']),('M4K2R5_20261216','81C3FC1310F979E54D5DC6AB50453F3219CCCF2AE291D609A491B0BB4672ECBC',['single6.py','single.csv']),('M4J2R3_20261216','811CD5FC7EAE38D4E2BCAD57C641B0BF2124C19227C71D4C5F83318E836DEEA8',['build.py']),('M4J2_20261216','780275D8F5E1480E469204E8DC977E479E3FF3870946F895FD3931CC27459A0A',['joint/REPORT.md'])]:
 s=p/d/'SHA256.txt';sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest().upper()
 assert sha(s)==h
 idx={v[66:]:v[:64]for v in s.read_text().splitlines()}
 for name in items:
  assert sha(p/d/name)==idx[name]
  src[d+'/'+name]=idx[name]
Path('source.json').write_text(json.dumps(src,indent=2))
def rows(n):return list(csv.DictReader((p/n).open(encoding='utf-8-sig')))
def key(r):return (int(r.get('id',r.get('i'))),r['end'],*(float(r[n]) for n in ['k','gap','lead']))
orig={key(r):r for r in rows('M4K2_20261216/return_dp.csv')}
old=rows('M4K2R5_20261216/single.csv')
assert len(orig)==10560 and len(old)==20400
lim={g:.95*max(abs(float(r['T']))for r in old if r['group']==g)for g in ['foot','challenge']}
a=[r for r in old if abs(float(r['T']))>lim.get(r['group'],1e9)]
n=len(a);assert n==6600
def c(name):return np.array([float(r.get(name,orig[key(r)].get(name)))for r in a])
V,M,T,N,s,k,g,b=map(c,'V M T N side k gap lead'.split())
R=(sqrt(65)+sqrt(14.25))/2;G=69000/2.66
C=22/G/(pi*5.38**4/2);U=22/G/(pi*(7**4-5.5**4)/2)
# Generalized d,p,t,A,q. N signed challenge, +pull.
def run(sign,kw,r,l,h,ki,ks,ky,dy,bpin,dual,shear):
 y=np.array([V,M,T,sign*abs(N),T*0,T*0]).T.copy()
 D=np.zeros((n,10,6));K=np.ones((n,10));H=K*0;bias=K*0
 D[:,:5,0]=1;D[:,:5,1]=[2.5,37.5,-2.7,5.5,34.5];D[:,2,2]=s*R
 K[:,:2]=k[:,None];K[:,2]=253006.10365360818;K[:,3:5]=ki
 H[:,:2]=g[:,None]/2;H[:,2]=.01;H[:,3:5]=.10+g[:,None]/2;bias[:,2]=b/2
 D[:,5:7,3]=1;D[:,5:7,1]=[-6.6,6.6];K[:,5:7]=ks
 D[:,7,2]=-1;D[:,7,4]=1;K[:,7]=1/(C+U);bias[:,7]=U*T
 # last 2 spare
 D[:,8,5]=1;K[:,8]=ky;D=D[:,:9];K=K[:,:9];H=H[:,:9];bias=bias[:,:9]
 B=np.array([[0,-r,0,1,0,0],[0,0,0,0,-r,1],[0,r,0,1,0,0],[0,0,0,0,r,1]])
 # opposite tongue in place when dual. E, G for steel pin assumed.
 if dual:
  D=np.concatenate((D,D[:,2:3]),1);D[:,-1,2]*=-1
  K=np.c_[K,K[:,2]];bias=np.c_[bias,bias[:,2]];H=np.c_[H,H[:,2]]
 if bpin:
  a0=r-bpin;I=np.pi*3**4/64;Ep=200000.;Gp=Ep/2.6
  CC=a0**2*np.array([[a0+2*bpin,bpin],[bpin,a0+2*bpin]])/(3*Ep*I)
  if shear:CC+=(a0*np.eye(2)+a0**2/(2*bpin)*np.array([[1,-1],[-1,1]]))/(.9*Gp*np.pi*2.25)
  Winv=np.kron(np.linalg.inv(CC),np.eye(2))
  B=np.c_[B,-np.eye(4)]
  D=np.pad(D,((0,0),(0,0),(0,4)))
  y=np.pad(y,((0,0),(0,4)))
 def eval0(x,full=False):
  z=(D@x[...,None])[...,0]-bias
  u=z-np.clip(z,-H,H);u[:,5:7]=np.minimum(0,z[:,5:7])
  v=(x@B.T).reshape(n,2,2);v[:,:,0]+=np.array([ax-skew/2,ax+skew/2]);v[:,:,1]+=dy;inside=abs(v[:,:,1])<l
  v[:,:,1]-=np.clip(v[:,:,1],-l,l)
  norm=np.maximum(np.linalg.norm(v,axis=2),1e-12)
  w=v/np.maximum(norm[:,:,None],1e-12)
  delta=np.maximum(0,norm-h)
  E=.5*np.sum(K*u*u,1)+.5*kw*np.sum(delta**2,1)-np.sum(y*x,1)
  if bpin:E+=.5*np.sum((x[:,6:]@Winv)*x[:,6:],1)
  if not full:return E
  f=K*u;fc=kw*delta[:,:,None]*w
  grad=(D.transpose(0,2,1)@f[...,None])[...,0]+fc.reshape(n,4)@B-y
  J=D.transpose(0,2,1)@((K*(u!=0))[:,:,None]*D)
  if bpin:
   grad[:,6:]+=x[:,6:]@Winv;J[:,6:,6:]+=Winv
  for i in [0,1]:
   t=w[:,i,:]@B[i*2:i*2+2];q=delta[:,i]/norm[:,i]
   J+=kw*((delta[:,i]>0)*(1-q))[:,None,None]*(t[:,:,None]*t[:,None,:])
   J+=kw*q[:,None,None]*(np.outer(B[2*i],B[2*i])+np.outer(B[2*i+1],B[2*i+1])*(~inside[:,i,None,None]))
  return E,grad,J,f,fc
 d0=c('near')/k+g/2*np.sign(c('near'))
 x=np.column_stack([d0-2.5*c('tilt'),c('tilt'),c('theta'),np.full(n,.04 if sign>0 else -.01),c('theta')+U*T,0*T])
 if bpin:x=np.pad(x,((0,0),(0,4)))
 for it in range(100):
  E,grad,J,f,fc=eval0(x,True)
  err=np.max(abs(grad),axis=1)
  if max(err)<1e-6:break
  if it>5 and sum(err>1e-6)==0:break
  step=np.linalg.solve(J+np.diag([10.,100.,1.,100.,1.,1.]+([1.]*4 if bpin else [])),grad[...,None])[...,0]
  step[err<1e-7]=0
  for i in range(25):
   q=eval0(x-step)>E-.01*np.sum(grad*step,1)+1.e-11
   if not q.any():break
   step[q]*=.5
  x-=step
 E,grad,J,f,fc=eval0(x,True);err=np.max(abs(grad),axis=1)
 print(sign,kw,r,l,h,ki,ks,it,max(err),sum(err>1e-5),flush=True)
 return dict(dog2=(f[:,-1] if dual else 0*T),w1=(x[:,6] if bpin else 0*T),w2=(x[:,8] if bpin else 0*T),t1=(x[:,7] if bpin else 0*T),t2=(x[:,9] if bpin else 0*T),ky=np.full(n,ky),dy=np.full(n,dy),u=x[:,5],sign=np.full(n,sign),wallK=np.full(n,kw),r=np.full(n,r),half=np.full(n,l),clearance=np.full(n,h),innerK=np.full(n,ki),shoulderK=np.full(n,ks),d=x[:,0],phi=x[:,1],theta=x[:,2],pull=x[:,3],q=x[:,4],near=f[:,0],far=f[:,1],dog=f[:,2],innerA=f[:,3],innerB=f[:,4],sh1=f[:,5],sh2=f[:,6],pinT=-f[:,7],X1=fc[:,0,0],Y1=fc[:,0,1],X2=fc[:,1,0],Y2=fc[:,1,1],err=err)

