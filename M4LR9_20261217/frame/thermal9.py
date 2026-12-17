from support import *
# Conditional linear sliding sensitivity. The matching axial force acts at
# one of the two 110-degree fixed shoulders, or at their centre.
ids=np.array([0,2,3,4,5])
cg0=np.array([-1.768956,-.144825,131.834322])-O
W=np.array([0.,0.,-6.934317])
def calc(a,dt,ms,offset=(0,0),mult=1,h=0,mu=0,jaw=0,dec=0,k=1000):
 D,G,L,M,Y=ms
 G=G+((L[:,0]==110)*h)[:,None]-dec
 n=np.array([cos(radians(110)),0,sin(radians(110))])
 shoulder=78.5*n+jaw*13*np.cross(n,e)
 counter=np.r_[e,np.cross(shoulder,e)/100]
 C=D+mu*(Y-counter)*(L[:,1]>0)[:,None]
 B=D[:,ids];A=C[:,ids]
 cg=cg0+np.r_[offset,0]
 F=np.r_[W,np.cross(cg,W)/100]*mult
 m=G.shape[1]
 X=np.full((5,m),np.nan);P=np.full_like(G,np.nan)
 # solve one nominal and reuse the exact active-set equations where admissible
 todo=np.arange(m)
 fails=0
 while len(todo):
  i=todo[0]
  try:
   q,p,_=load(D,G[:,i],M[:,i],k,F)
   act=p>1e-9
   for nn in range(10):
    U=A[act].T
    xt=np.linalg.solve(U@B[act],F[ids,None]/k-U@G[act][:,todo])
    pt=-k*(G[:,todo]+B@xt)
    if np.array_equal(act,pt[:,0]>0):break
    act=pt[:,0]>0
   else:raise AssertionError
   assert np.linalg.matrix_rank(B[act])==5
   ok=np.all((pt>0)==act[:,None],axis=0)
   assert ok[0]
   X[:,todo[ok]]=xt[:,ok];P[:,todo[ok]]=np.maximum(pt[:,ok],0);todo=todo[~ok]
  except (AssertionError,np.linalg.LinAlgError):
   fails+=1;todo=todo[1:]
 Q=M.copy();Q[ids]=X
 sums=P.reshape(4,16,m).sum(1)
 err=np.max(abs(C.T@P+F[:,None]),axis=0)
 assert np.nanmax(err)<1e-8
 drop=(M[2]-Q[2])+((M[3]-Q[3])*cg[1]-(M[4]-Q[4])*cg[0])/100
 # end travel at angles and corners from R8 loaded transform
 claw=[];backup=[];end=[]
 for ang,y,s1,s2,s3 in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
  n=np.r_[cos(radians(ang)),0,sin(radians(ang))];t=np.cross(n,e)
  pt=n*72+(y+s2*6)*e;j=np.linalg.norm(a['X']-pt,axis=1).argmin()
  off=n*11*s1+t*13*s3;v=pt+off-O
  u=a['D'].reshape(-1,6,m)[j]
  val=Q[1]+(Q[5]*v[0]-Q[3]*v[2])/100+23e-6*dt*v[1]-u[1]-u[5]*off[0]+u[3]*off[2]
  if y>0:end.append(val)
  elif ang==110:claw.append(val)
  else:backup.append(val)
 return dict(delta=dt,opening=h,dx=offset[0],dy=offset[1],mult=mult,mu=mu,jaw=jaw,deduct=dec,k=k,rows=m,fails=fails,three=sum((sums>1e-7).sum(0)==3),four=sum((sums>1e-7).sum(0)==4),C0=sum(sums[2]<1e-7),D0=sum(sums[3]<1e-7),
  **{name+suffix:op(s) for name,s in zip('ABCD',sums) for suffix,op in [('min',np.nanmin),('max',np.nanmax)]},Czmin=np.nanmin(D[32:48,2]@P[32:48]),Dzmin=np.nanmin(D[48:,2]@P[48:]),
  peak=np.nanmax(P),normalFree=np.nanmax(sums[1]+sums[3]),axial=abs(mu)*np.nanmax(sums[1]+sums[3]),drop=np.nanmax(drop),init=np.min(G+D@M),fixed=.10-np.nanmax(np.abs(claw)),secondary=.34-np.nanmax(np.abs(backup)),free=.90-np.nanmax(np.abs(end)),err=np.nanmax(err)),Q,P
if __name__=='__main__':
 grid=[];tilt=[];direct=[]
 for tag in ['QN','QS','QF','QE']:
  a=dict(np.load('../'+tag+'_tray.npz'))
  for dt in [*range(-60,-19),-10,0,10,20,30,40,50,60]:
   ms=fit(a,dt)
   for h in [0,.06]:
    r,Q,P=calc(a,dt,ms,h=h);grid.append(dict(tag=tag,**r))
    if dt in [-60,-40,0,60]:
     for i in range(len(a['ix'])):
      direct.append(dict(tag=tag,delta=dt,opening=h,ix=a['ix'][i],flip=a['flip'][i],**dict(zip('ABCD',P[:,i].reshape(4,16).sum(1))),**dict(zip(['x','y','z','rx100','ry100','rz100'],Q[:,i]))))
     for x,y in product([-5,5],[-15,15]):
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,offset=(x,y))[0]))
     for mu,jaw in product([-.2,.2],[-1,1]):
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,mu=mu,jaw=jaw)[0]))
     for kwargs in [dict(mult=3),dict(dec=.03),dict(k=10000)]:
      tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h,**kwargs)[0]))
   if dt==-60:
    for h in [.04,.045,.05,.055,.065,.07]:
     tilt.append(dict(tag=tag,**calc(a,dt,ms,h=h)[0]))
  print(tag,len(grid),len(tilt),flush=True)
 wr('grid',grid);wr('challenge',tilt);wr('reaction',direct)

