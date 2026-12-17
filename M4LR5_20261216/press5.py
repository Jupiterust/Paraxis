from hole import trial
from solver import *
rows=[]
for tag in ('V3free','V3','I'):
 z=np.load(tag+'.npz')
 e=z['ear'];s=e[:,:,:,:,:2];M=s.mean(axis=3,keepdims=True);flag=np.array([[m[1]=='3'or m[1]=='2'and i==1 for i in range(2)] for m in mot])[:,:,None,None,None,None]
 rr=np.where(flag,14.25,14.65)
 for t in [1.5,1.8]:
  h=13-(t+.1)/2
  ww=M+(s-M)*rr/h
  W=np.linalg.norm(ww,axis=4)
  j,i,u,l,k=np.unravel_index(W.argmax(),W.shape)
  Q=ww[j,i,:,l,:,k]
  mb=(np.linalg.norm(s,axis=4)*(rr[...,0]-h)*32*4.5/np.pi/(4.5**4-np.where(flag[...,0],2,3)**4)).max()
  print(tag,t,mot[j],110+60*i,l,k,Q,mb,flush=True)
  for a in ([.25,.15] if tag=='V3free' else [.25]):
   for r in trial(a,Q):
    rows.append(dict(tag=tag,t=t,motor=mot[j],angle=110+60*i,side=l,case=k,n1=Q[0,0],y1=Q[0,1],n2=Q[1,0],y2=Q[1,1],bend=mb,bearing=W.max()/(6*(t-.1)),p_adj=r['p']*1.4/(t-.1),vm_adj=r['vm']*1.5/t,**r))
   wr('press',rows)

