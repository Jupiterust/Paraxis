import numpy as np,csv,time,sys
from pathlib import Path
import scipy.linalg as la
p=Path("E:/Paraxis/M4LR10_20261217")
def read(k):return list(csv.DictReader(open(str(k)+'.csv',encoding='utf-8-sig')))
def save(k,r):
 with open(k+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
d=np.load('normal.npz');H,M,A,D,P,n=[d[k]for k in ('H','M','A','D','P','n')]
S=np.load(p/'arm/RC2_2.4.npz')['H']
k0=80000/(7*np.pi/2)
def solve(w,gap,k,tilt=0.):
 # tilt is a trial radial crown/relief at each end, not rigid-body angular offset
 C=H+np.diag(1/(k*A));c0=M@w[[0,3]];dc=gap+tilt*np.abs(P[:,0]/7.)**2
 t=w[[1,2,4,5]]
 active=np.ones(len(A),bool)
 steps=0
 alpha=0.
 increment=1.
 while True:
  c=c0+alpha*dc
  trial=active.copy()
  for it in range(20):
   idx=np.where(trial)[0];B=D[idx]
   if len(idx)<4 or np.linalg.matrix_rank(B)<4:break
   U=la.solve(C[np.ix_(idx,idx)],np.column_stack((B,c[idx])),assume_a='pos',check_finite=False)
   x=np.linalg.solve(B.T@U[:,:4],t+B.T@U[:,4]);steps+=1
   F=np.zeros(len(A));F[idx]=U[:,:4]@x-U[:,4]
   slack=C@F+c-D@x
   updated=F-slack/np.diag(C)>-1.e-9
   if np.array_equal(trial,updated):
    active=trial;break
   trial=updated
  else:it=20
  if len(idx)<4 or np.linalg.matrix_rank(B)<4 or it==20:
   assert alpha>0 and increment>1.e-6,(t,gap,k)
   alpha=previous+increment/2;increment/=2
  elif alpha==1. or np.max(dc)==0:break
  else:
   previous=alpha;increment=min(1.-alpha,increment*2.);alpha+=increment
 assert np.min(F)>-1e-7 and np.min(slack)>-1e-9 and np.max(abs(slack*F))<1e-8
 assert np.max(abs(D.T@F-t))<1e-6
 return F,slack,x,steps
def select():
 raw=read(p/'eyes10')
 out=[]
 for tag in ('RN','RS','RF','RE','edge41'):
  sub=[r for r in raw if r['part']=='C2' and r['tag']==tag]
  def W(r):return np.array([float(r[x])for x in ('Fx','Fy','Fz','Mx','My','Mz')])
  for k,r in enumerate([max(sub,key=lambda r:float(r['radialSum'])),max(sub,key=lambda r:abs(float(r['Fx']))),max([r for r in sub if int(r['mirror'])==0],key=lambda r:float(r['radialSum']))]):
   out.append((dict(tag=tag,load=['radial','axial','archive'][k],ix=r['ix'],mirror=r['mirror'],motor=r['motor'],scene=r['scene']),W(r)))
 return out
def summarize(name,w,gap,k,relief):
 F,g,x,it=solve(w,gap,k,relief)
 pressure=F/A
 centre=F@P[:,0]/F.sum()
 # effective axial participation, line histogram via equivalent-area product
 out=dict(**name,clearance=gap,k=k,relief=relief,steps=it,fmin=F.min(),gmin=g.min(),res=max(abs(F*g)),balance=max(abs(D.T@F-w[[1,2,4,5]])),N=F.sum(),pmax=pressure.max(),px=P[pressure.argmax(),0],outer2=F[abs(P[:,0])>5].sum()/F.sum(),active=A[F>1e-7].sum(),Aeff=F.sum()**2/(F@pressure),Mrad=np.hypot(*x[2:])*1000,U=np.hypot(*x[:2]),Urigid=np.hypot(*(S@w)[1:3]),tilt0=np.hypot(*(S@w)[4:])*1000)
 return out,np.r_[w,F,g,x]
if __name__=='__main__':
 rows=[];fields=[]
 for desc,w in select():
  for gap,k,relief in [(0,k0,0),(.01,k0,0),(.02,k0,0),(.04,k0,0),(.02,k0/4,0),(.02,k0*4,0),(.02,k0,.02)]:
   r,f=summarize(desc,w,gap,k,relief)
   rows.append(r);fields.append(f)
   if r['load']=='radial':print(r['tag'],gap,round(k),relief,*[round(r[z],4)for z in ('pmax','Mrad','tilt0','outer2','active','Aeff')])
 save('contact',rows);np.savez_compressed('map.npz',w=np.array(fields)[:,:6],F=np.array(fields)[:,6:582],g=np.array(fields)[:,582:-4],x=np.array(fields)[:,-4:])
 print('rows',len(rows),'max iter',max(r['steps']for r in rows))
