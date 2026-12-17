"""Linearized opposite key and dog patches, coordinates in mm, micrometres, milliradians."""
from audit17 import read,write,N
import numpy as np,math,itertools
from pathlib import Path
src=Path('E:/Paraxis/M4LR18_20261217')
torque=N(read(src/'keys/pad')[0],'T')
faces=[t for t in read(src/'keys/nom') if t['kind']=='N' and t['end']=='5.29']
def case(f,T,K,H,lag,sx,sz,flip,n):
 x,w,h=[N(f,k)for k in ('x','w','h')]
 u=(np.arange(n)+.5)/n
 sign,i,j=np.meshgrid([1,-1],u,u,indexing='ij')
 a=w*h/n**2
 r=(x+w*i).ravel()
 g=(30-sign*lag/2+(sx*(i-.5)+sz*(j-.5))*(sign if flip else 1)).ravel()
 sign=sign.ravel()
 # minimize elastic energy less work, using bilateral assumed contacts and releasing tensile patches
 C=K*a*.001
 A=np.ones(len(r),bool)
 for it in range(40):
  m=r[A];s=sign[A];q=g[A]
  if H<0:
   angle=(T/C+m@q)/(m@m);v=0.
  else:
   mat=np.array([[m@m,m@s],[m@s,s@s+H/C]])
   angle,v=np.linalg.solve(mat,[T/C+m@q,s@q])
  disp=r*angle+v*sign-g
  active=disp>0
  if np.array_equal(A,active):break
  A=active
 else:raise ValueError('contact mask did not settle')
 P=K*.001*np.maximum(disp,0);F=a*P
 net=sign@F
 eq=max(abs(F@r-T),0 if H<0 else abs(net+H*v))
 assert eq<1e-6
 peaks=P.reshape(2,-1).max(1)
 load=F.reshape(2,-1).sum(1)
 return dict(turn=math.degrees(angle*.001),shift=v,net=net,share=max(load)/sum(load),pmax=P.max(),left=load[0],right=load[1],eq=eq,contact=np.mean(A),minGap=min(g),maxGap=max(g))
if __name__=='__main__':
 ans=[]
 for T,K,H,defect,n in itertools.product([torque,500],[5e4,2e5,5e5],[0.,1.,10.,100.,-1],[(0,0,0,0),(4,0,0,0),(8,0,0,0),(8,-4,-4,0),(8,4,4,1),(2,3,0,0),(16,0,0,0)],[16,48,96]):
  lag,sx,sz,flip=defect
  t=dict(T=T,K=K,H=H,lag=lag,sx=sx,sz=sz,flip=flip,n=n)
  for f in faces:
   for k,v in case(f,T,K,H,lag,sx,sz,flip,n).items():t[f['part']+'_'+k]=v
  t['stop']=.1+t['key_turn']+t['dog_turn']
  t['walk']=math.hypot(t['key_shift'],t['dog_shift'])
  ans.append(t)
 write('pair19',ans)
 hist=read(src/'keys/pad');err=[]
 for t in ans:
  if t['H']!=-1 or t['flip'] or (t["lag"]==8 and not t["sx"]):continue
  z=next(a for a in hist if a['kind']=='N' and all(N(a,i)==t[j]for i,j in zip(['T','k','lag','sx','sz','n'],['T','K','lag','sx','sz','n'])))
  err.append(max(abs(t[i]-N(z,i))for i in ['key_pmax','dog_pmax','stop']))
 print(len(ans),len(err),max(err));assert max(err)<1e-6
 for t in ans:
  if t['T']<300 and t['K']==2e5 and t['n']==96 and (t['lag']==4 or t['sx']==-4):print([round(t[k],4)for k in ('H','lag','key_share','key_pmax','dog_pmax','walk','stop')])

