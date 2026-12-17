import numpy as np,skfem as sk
from scipy.sparse.linalg import spsolve
from skfem.models.elasticity import linear_elasticity,lame_parameters
from solver import wr
def trial(L,n):
 # mapped quadratic strip, 1 N/mm2 longitudinal tension at thin end
 a=.8/n;N=round(12/a)
 xs=np.r_[np.linspace(-12,0,N+1),np.linspace(0,L,round(L/a)+1)[1:],np.linspace(L,L+12,N+1)[1:]]
 p=np.clip(xs/L,0,1)
 h=1.5-.7*p**3*(10-15*p+6*p*p)
 m=sk.MeshTri.init_tensor(xs,np.linspace(0,1,n+1))
 m.p[1]*=np.interp(m.p[0],xs,h)
 b=sk.Basis(m,sk.ElementVector(sk.ElementTriP2()),intorder=3)
 lm,mu=lame_parameters(69000,.33);lm=2*mu*lm/(lm+2*mu)
 K=sk.asm(linear_elasticity(lm,mu),b).tocsr()
 F=np.zeros(b.N);pt=b.doflocs[:,::2]
 for end,H,sign in [(-12,1.5,-1),(12+L,.8,1)]:
  ix=np.where(abs(pt[0]-end)<1e-6)[0];ix=ix[pt[1,ix].argsort()]
  assert len(ix)==2*n+1
  for i in range(n):
   idx=ix[2*i:2*i+3]
   F[2*idx]+=sign*(.8/H+(.4-H/2)*.8*12/H**3*(pt[1,idx]-H/2))*np.array([1,4,1])*H/n/6
 assert abs(F.sum())<1e-9 and abs(F[::2]@pt[1])<1e-9
 A=np.argmin(np.linalg.norm(pt.T-[-12,0],axis=1));B=np.argmin(np.linalg.norm(pt.T-[L+12,0],axis=1))
 free=np.setdiff1d(np.arange(b.N),[2*A,2*A+1,2*B+1]);u=np.zeros(b.N)
 u[free]=spsolve(K[free,:][:,free],F[free])
 err=abs(K@u-F).max()
 # sample strain at vertices of each P2 triangle with discontinuous one-sided stress
 f=sk.Basis(m,sk.ElementVector(sk.ElementTriP2()),quadrature=(np.array([[0.,1.,0.],[0.,0.,1.]]),np.ones(3)/6))
 d=f.interpolate(u).grad;tr=d[0,0]+d[1,1]
 x=2*mu*d[0,0]+lm*tr;y=2*mu*d[1,1]+lm*tr;z=mu*(d[1,0]+d[0,1])
 vm=np.sqrt(x*x+y*y-x*y+3*z*z);X,Y=f.global_coordinates()
 v=np.where((X>=-2)&(X<=L+2),vm,-1);loc=np.unravel_index(v.argmax(),v.shape)
 return dict(length=L,layers=n,dof=b.N,err=err,maxVM=v.max(),maxX=abs(x[(X>=-2)&(X<=L+2)]).max(),x=X[loc],z=Y[loc],end=vm[X>L+9].mean())
if __name__=='__main__':
 rows=[]
 for L in [1,2,4,6]:
  for n in [8,16,24]:
   r=trial(L,n);print(r,flush=True);rows.append(r)
 wr('coupon',rows)
