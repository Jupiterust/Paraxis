from joint12 import *
# axially trapped sleeve, free to rock and shift, no transverse force or couple at end faces
from scipy.linalg import null_space
from scipy.optimize import minimize
def run(k,F,K,gap,n):
 a,b=(65.42,81.95) if k[0]=='L' else (65.95,81.42)
 L=b-a;h=L/n;x=(np.arange(n)+.5)*h;X=np.c_[np.ones(n),x]
 u,w=np.polynomial.legendre.leggauss(24);s=73+7*u;t=b-s
 f=w[:,None]*7*(F[1:3]/14+np.outer(12*(s-73)/14**3,[F[5],-F[4]]))
 rhs=np.vstack((f.sum(0),t@f))
 H=shear(x,x,12,8);S=shear(x,x,14,12.02);B=H+S+np.eye(n)/(K*h);e=shear(x,t,14,12.02)@f
 # proximal gradient plus exact projection onto X'R=rhs with dual splitting
 rho=1/(K*h)
 Q=np.block([[B+rho*np.eye(n),-X],[X.T,np.zeros((2,2))]])
 M=np.linalg.inv(Q)
 y=np.zeros((n,2));z=y.copy()
 for i in range(15000):
  out=M@np.vstack((e+rho*(z-y),rhs));r=out[:-2];c=out[-2:]
  v=r+y;z=v*np.maximum(1-gap/(rho*np.maximum(np.linalg.norm(v,axis=1),1e-18)),0)[:,None]
  y+=r-z
  if i%10==0:
   rel=e+X@c-(H+S)@r
   err=abs(r-K*h*rel*np.maximum(0,1-gap/np.maximum(1e-15,np.linalg.norm(rel,axis=1)))[:,None]).max()
   if err<1e-6:break
 assert err<1e-5 and abs(X.T@r-rhs).max()<1e-6,(i,err)
 m=np.linspace(0,L,241)
 ms=np.maximum(t-m[:,None],0)@f-np.maximum(x-m[:,None],0)@r
 ma=np.maximum(x-m[:,None],0)@r
 flex=lambda M,d,u:np.linalg.norm(M,axis=1).max()*32*d/np.pi/(d**4-u**4)
 return dict(n=n,gap=gap,K=K,rigidTilt=1000*np.linalg.norm(c[1]),shaft=flex(ma,12,8),sleeve=flex(ms,14,12.02),line=np.linalg.norm(r,axis=1).max()/h,active=(np.linalg.norm(r,axis=1)>1e-5).sum(),move=np.linalg.norm(rel,axis=1).max(),iter=i,err=err,balance=abs(X.T@r-rhs).max())
rr=[]
for rec in table(p.parent/'M4LR11_20261217'/'shaft'):
 if rec['tag']not in ['RN','RS','RF','RE','edge14','edge41']:continue
 z=np.load(p/(rec['tag']+'.npz'));i=['LC','LD','RC','RD'].index(rec['key'])
 j=np.where((z['ix']==int(rec['ix']))&(z['flip']==float(rec['flip'])))[0][0]
 for n,K,gap in [(32,5e4,.01),(64,5e4,.01)]+[(48,k,q)for k in (1e4,5e4,2e5)for q in (0,.005,.01,.02)]:
  t=run(rec['key'],z['w'][2*i+1,:,j],K,gap,n)
  rr.append(dict(**rec,**t))
write('rock',rr);print(len(rr),max(t['err']for t in rr),max(t['iter']for t in rr))
for t in rr:
 if t['key']=='LC'and t['tag']=='RS'and t['K']==5e4:print(*[round(t[k],5)for k in ['n','gap','rigidTilt','shaft','sleeve','line','active','move']])

