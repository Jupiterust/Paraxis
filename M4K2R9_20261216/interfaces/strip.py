import numpy as np
def norm(a):return np.linalg.norm(a,axis=-1)
def solve(K,C,g,gap,off,D):

 z=np.zeros_like(D);z[:,2]=np.sign(D[:,2])*g.mean()

 allid=np.arange(len(z))

 ids=allid

 def calc(x,ids):

  u=x@L.T-errors[ids]

  a=u-u.clip(-g,g)

  v=x[:,:2]-off

  s=np.maximum(norm(v),1e-30);n=v/s[:,None];b=np.maximum(s-gap,0)

  E=(a*a).sum(1)*K/(2*m)+C/2*b*b-(D[ids]*x).sum(1)

  return E,a,n,b,s

 for step in range(600):

  x=z[ids]

  E,a,n,b,s=calc(x,ids)

  J=(a!=0).astype(float).reshape(-1,3*m)@np.einsum('ki,kj->kij',L,L).reshape(3*m,9)

  J=J.reshape(-1,3,3)*K/m

  J[:,:2,:2]+=C*((b/s)[:,None,None]*np.eye(2)+((b>0)*gap/s)[:,None,None]*n[:,:,None]*n[:,None,:])

  d=a@L*(K/m)-D[ids];d[:,:2]+=C*b[:,None]*n

  good=norm(d)<1e-7

  if good.all(): break

  J=J[~good];d=d[~good];ids=ids[~good];E=E[~good];x=x[~good]

  # damping only when active set deficient

  defic=np.linalg.matrix_rank(J)<3

  J[defic]+=np.eye(3)*K*.002

  direction=np.linalg.solve(J,-d[...,None])[...,0]

  slope=(d*direction).sum(1)

  for line in range(40):

   y=x+direction;En=calc(y,ids)[0]

   fail=En>E+1e-4*slope+1e-12

   if not fail.any():break

   direction[fail]*=.5;slope[fail]*=.5

  assert not fail.any() and (slope<0).all()

  z[ids]=y

 else: raise ValueError((step,len(ids),ids[:3],norm(d).max()))

 E,a,n,b,s=calc(z,allid)

 f=a*(K/m);Q=C*b[:,None]*n

 res=f@L-D;res[:,:2]+=Q

 assert np.max(norm(res))<1.01e-7

 return z,f,Q,step

