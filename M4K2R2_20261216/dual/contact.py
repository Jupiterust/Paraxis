import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from react import *
from scipy.linalg import cho_factor,cho_solve
def stiffness(tag,j,n,K):
 m,t,s=dim(tag,j)
 w=m['w']/n;d=m['d'];D=m['D'];I=math.pi*(D**4-d**4)/64;A=math.pi*(D*D-d*d)/4
 x=(t[:,None]+(np.arange(n)+.5-n/2)*w).flatten()
 mat=np.eye(len(x))/(K*w)
 dx=np.diff(x)
 for a in [-1,1]:
  p=x[:-1]+(.5+a/12**.5)*dx
  v=p[:,None]-x
  B=v.clip(0);C=(v>0).astype(float)
  mat+=((B.T*dx)@B/I+2.6*(C.T*dx)@C/(A*.85))/(2*205000)
 xa=np.repeat(s==1,n);xb=~xa
 L=np.mean(x)
 H=np.kron(mat,np.eye(2));Q=np.kron(np.stack([xa,xa*(x-L)/20,xb,xb*(x-L)/20]),np.eye(2))
 return H,Q,L,x,w,2*I/D
def solve(H,Q,r,g):
 f=Q.T@np.linalg.solve(Q@Q.T,r)
 def cost(z):
  return z@H@z/2+g*np.sqrt((z.reshape(-1,2)**2).sum(1)+eps*eps).sum()
 for eps in (20,2,.2,.02,.002,.0002,.00002):
  for it in range(60):
   v=f.reshape(-1,2)
   b=np.sqrt((v*v).sum(1)+eps*eps)
   u=v/b[:,None]
   q=H@f+g*u.ravel()
   h=H.copy()
   for a in range(2):
    for d in range(2):h[a::2,d::2].flat[::len(v)+1]+=g/b*((a==d)-u[:,a]*u[:,d])
   Y=cho_solve(cho_factor(h),np.column_stack([q,Q.T]))
   z=Y[:,0];U=Y[:,1:]
   lam=np.linalg.solve(Q@U,Q@z+(r-Q@f))
   step=U@lam-z
   norm=np.max(abs(step));res=np.max(abs(q-Q.T@lam))
   if norm<1e-5 and (eps>3e-5 or res<1e-7):break
   alpha=1
   while norm>1e-5 and cost(f+alpha*step)>cost(f)+1e-11:
    alpha*=.5
    if alpha<1e-11:raise ArithmeticError
   f+=alpha*step
  else:raise ArithmeticError(norm,res,eps)
 assert max(abs(Q@f-r))<1e-7
 return v,res
def scan(tag,j,n,K,g):
 rows,V,W=load(j)
 meta,t,s=dim(tag,j)
 H,Q,L,x,w,Z=stiffness(tag,j,n,K)
 picks={0,1,88,89,92,93,150,151,153,154,156,157,164,165,166,167,173}
 for k,row in enumerate(rows):
  if row['i'] not in picks:continue
  r=np.r_[V[k],(W[k]-L*V[k])/20];rhs=np.r_[r,-r]
  f,res=solve(H,Q,rhs,g)
  m=np.maximum(0,x[:,None]-x)@f
  arm=np.linalg.norm(f,axis=1)/meta['D']/w
  q=dict(tag=tag,i=row['i'],j=j,branch=row['k'],frac=row['frac'],n=n,K=K,g=g,strip_peak=max(arm),max_y=x[np.argmax(arm)],pin_bend=max(np.linalg.norm(m,axis=1))/Z,eq=max(abs(Q@f.ravel()-rhs)),stationarity=res)
  yield q
if __name__=='__main__':
 dat=[]
 for j in 'CD':
  for tag,n,K,g in [('D10',12,80000,.02),('D10',24,80000,.02),('D10',12,20000,.02),('D10',12,200000,.02),('D10',12,80000,.01),('D10wide',12,80000,.02),('compact',12,80000,.02),('D12',12,80000,.02)]:
   tmp=list(scan(tag,j,n,K,g))
   dat+=tmp
   print(tag,j,n,K,g,*[max((round(t[k],3),t['i']) for t in tmp if (t['i']<96)==foot) for foot in [True,False] for k in ['strip_peak','pin_bend']],flush=True)
 put('contact.csv',dat)
