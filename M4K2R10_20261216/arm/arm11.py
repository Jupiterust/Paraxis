from base11 import *
from case11 import exports,sects,flag
from itertools import product
old=data('sections')
out=[];detail=[];thresholds=[]
for i,(cases,dim,fl,mo,keys,R0,v,mom,ut)in exports.items():
 S=sects[str(i)]
 A=np.array(S['face']);H=np.array(S['heads']);W=H[:,0]/H[:,0,:1]
 e=np.array(list(product([-1,1],repeat=6)))
 n=len(fl)
 groups=np.array([flag(c[0]) for c in cases])
 for err in [0,.05,.1]:
  mult=1+err*(e if err else e[:1])
  a=dim@np.linalg.inv(A);b=(mult@W)@np.linalg.inv(A)
  assert (b[:,0]>22*np.linalg.norm(b[:,1:],axis=1)).all()
  def lower(P):
   return a[:,0,None]+b[None,:,0]*P-22*np.hypot(a[:,1,None]+b[None,:,1]*P,a[:,2,None]+b[None,:,2]*P)
  # positive homogeneity => worst of the finite set has a unique nonnegative threshold
  c=a[:,0,None]**2-484*np.sum(a[:,1:]**2,axis=1)[:,None]
  d=b[:,0]**2-484*np.sum(b[:,1:]**2,axis=1)
  L=a[:,0,None]*b[:,0]-484*(a[:,1:]@b[:,1:].T)
  req=np.maximum(0,(np.sqrt(np.maximum(0,L**2-c*d))-L)/d)
  P=1250.
  lo=lower(P)
  for group in ('foot','challenge','Q1','450'):
   G=groups==group;u,j=np.unravel_index(np.argmax(req*G[:,None]),lo.shape)
   assert lower(req[u,j])[G].min()>-1e-7
   thresholds.append(dict(i=i,dev=err,group=group,count=G.sum()*len(mult),fail=(lo[G]<0).sum(),low=lo[G].min(),need=req[u,j],h=cases[u][0],k=cases[u][1],sg=cases[u][2],corner=j))
  if err>.05:continue
  for cut in S['cuts'][:6]:
   x=cut['x'];s=cut['section']
   assert len(s)==2 and s[0]['box'][2]>0>s[1]['box'][5]
   M=np.array([p['mat']for p in s])
   disk=np.array(cut['disk']);bs=np.array(cut['heads'])/H[:,0,:1]
   take=R0[None,:,:,0]+np.sign(keys)*ut[None,:,None,0]*2.23<x
   F=(take[:,:,:,None]*v).sum((1,2))
   G=(take[:,:,:,None]*mom).sum((1,2))
   contact=(a@disk)[:,None,:]+P*(b@disk-mult@bs)[None,:,:]
   D=np.broadcast_to(np.c_[F[:,0],x*F[:,1]-G[:,2],G[:,1]+x*F[:,2]][:,None,:],contact.shape).copy()
   D[:,:,1]+=x*contact[:,:,0]-contact[:,:,1]
   for weak in [0,1,2]:
    eff=np.array([.70 if weak==1 else 1.,.70 if weak==2 else 1.])
    K=np.einsum('i,ijk->jk',eff,M)
    z=D.reshape(-1,3)@np.linalg.inv(K)
    assert np.max(abs(z@K-D.reshape(-1,3)))<1e-6
    corners=np.array([[1,y,t] for a0 in s for y in [a0['box'][1],a0['box'][4]]for t in [a0['box'][2],a0['box'][5]]])
    sig=abs(z@corners.T).max(1).reshape(lo.shape)
    for group in ('foot','challenge','Q1','450'):
     mask=(groups==group)[:,None]&(lo>=0)
     if not mask.any():continue
     u,j=np.unravel_index(np.argmax(mask*sig),lo.shape)
     val=sig[u,j];coef=z[len(mult)*u+j]
     t=(M@coef)*eff[:,None]
     row=dict(i=i,dev=err,x=x,weak=weak,group=group,count=mask.sum(),sigma=val,h=cases[u][0],k=cases[u][1],sg=cases[u][2],corner=j,low=lo[u,j],Npos=t[0,0],Nneg=t[1,0],net=t[:,0].sum(),YZ=D[u,j,1],ZZ=D[u,j,2],sa=coef[0],sb=coef[1],sc=coef[2])
     if not weak and not err:
      check=next(w for w in old if int(w['i'])==i and float(w['x'])==x and w['group']==group and int(w['p'])==1250)
      assert abs(float(check['sig'])-val)<1e-5
     out.append(row)
save('face11',thresholds);save('arm11',out)
for err in [0,.05,.1]:
 for group in ['foot','challenge']:
  v=[q for q in thresholds if q['dev']==err and q['group']==group]
  print(err,group,max(q['need']for q in v),min(q['low']for q in v),sum(q['fail']for q in v))
  if err>.05:continue
  for weak in [0,1,2]:
   q=max((q for q in out if q['group']==group and q['dev']==err and q['weak']==weak),key=lambda q:q['sigma'])
   print(weak,*[round(q[k],3)for k in ['sigma','i','x','h','k','sg','corner','Npos','Nneg']])

