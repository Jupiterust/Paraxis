from pathlib import Path
import numpy as np,csv
from itertools import product
from math import cos,sin,radians
e=np.array([0.,1,0]);O=-88*e
def wr(k,rows):
 with open(k+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def fit(a,dt):
 x=a['X'];u=a['D'].reshape(len(x),6,-1)
 D=[];G=[];A=[];W=[];T=[];L=[]
 for ang,y,s1,s2,s3 in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
  n=np.r_[cos(radians(ang)),0,sin(radians(ang))];t=np.cross(n,e)
  p=n*72+(y+s2*6)*e;j=np.linalg.norm(x-p,axis=1).argmin()
  assert np.linalg.norm(x[j]-p)<1e-7
  # beam surface at actual 5-mm half-cover length
  off=n*(11*s1)+t*(13*s3)-s2*e;q=p+off-O
  uv=u[j,:3]+np.cross(u[j,3:].T,off).T
  for r,wt,lim in [(s1*n,1,.180),(s3*t,10,.065 if y<0 else .10),(e,4 if y<0 else 0,0)]:
   if wt==0:continue
   # expansion of gap surface including corner offset
   M=np.r_[r,np.cross(q,r)/100]
   h=r@uv-23e-6*dt*(q@r+lim)
   A.append(wt*M);T.append(wt*h)
   if lim:D.append(M);G.append(lim-h);L.append((ang,y))
 sol=np.linalg.lstsq(A,T,rcond=None)[0]
 return np.array(D),np.array(G),np.array(L),sol
def load(D,g,m,k,F):
 # regularized elastic active sets; remove penalty before acceptance
 ids=np.array([0,2,3,4,5]);B=D[:,ids];C=B.T;f=F[ids]
 x=m[ids].copy();n=len(f)
 for reg in [.01,.001,.0001,0.]:
  for it in range(100):
   res=g+B@x;act=res<0
   p=-k*np.minimum(res,0)
   grad=reg*x-C@p-f
   if np.max(abs(grad))<1e-9:break
   U=B[act];H=k*U.T@U+np.eye(n)*reg
   step=np.linalg.solve(H,-grad);s=B@step
   jump=1.
   for _ in range(50):
    dx=jump*step
    de=.5*k*(np.minimum(res+jump*s,0)**2-np.minimum(res,0)**2).sum()-f@dx+reg*(dx@x+dx@dx/2)
    if de<=jump*(grad@step)*.01+1e-15:break
    jump*=.5
   x+=dx
  assert np.max(abs(grad))<1e-8
 assert np.linalg.matrix_rank(B[act])==5
 q=m.copy();q[ids]=x
 return q,p,np.max(abs(grad))
def check(tags,name):
 r=[]
 for tag in tags:
  a=np.load('../'+tag+'_tray.npz')
  for dt in (-60,0,60):
   D,G,L,M=fit(a,dt)
   cg=np.array([-1.768956,-.144825,131.834322])-O
   W=np.array([0.,0.,-6.934317]);F=np.r_[W,np.cross(cg,W)/100]
   for k,mult,dec in [(1000,1,0),(1000,1,.03),(1000,3,0),(10000,1,0)]:
    for i in range(G.shape[1]):
     g=G[:,i]-dec;q,p,b=load(D,g,M[:,i],k,mult*F)
     def move(v):return q[:3]+np.cross(q[3:]/100,v)
     claw=[];free=[]
     for ang,y,s1,s2,s3 in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
      n=np.r_[cos(radians(ang)),0,sin(radians(ang))];t=np.cross(n,e)
      pt=n*72+(y+s2*6)*e;j=np.linalg.norm(a['X']-pt,axis=1).argmin()
      off=n*11*s1+t*13*s3;v=pt+off-O
      u=a['D'].reshape(-1,6,len(a['ix']))[j,:,i]
      val=(move(v)+23e-6*dt*v-u[:3]-np.cross(u[3:],off))[1]
      if y>0:free.append(val)
      elif ang==110:claw.append(val)
     sums=[p[(L[:,0]==aa)&(L[:,1]==y)].sum()for aa,y in product([110,170],[-88,88])]
     r.append(dict(tag=tag,dt=dt,k=k,mult=mult,deduct=dec,mirror=int(a['flip'][i]),ix=a['ix'][i],N=p.sum(),peak=p.max(),penetration=p.max()/k,contacts=sum(p>1e-7),cgDrop=(M[2,i]+np.cross(M[3:,i]/100,cg)[2]-move(cg)[2]),A=sums[0],B=sums[1],C=sums[2],D=sums[3],fixed=.10-max(map(abs,claw)),floatEnd=.90-max(map(abs,free)),balance=b))
 wr(name,r)
 for k,mult,dec in [(1000,1,0),(1000,1,.03),(1000,3,0),(10000,1,0)]:
  s=[t for t in r if t['k']==k and t['mult']==mult and t['deduct']==dec and t['dt']==-60]
  print(name,k,mult,dec,*[(q,round(float(min(t[q]for t in s)),6),round(float(max(t[q]for t in s)),6))for q in ['N','peak','cgDrop','fixed','floatEnd','balance']])
if __name__=='__main__':
 check(['AN','NN','NS','NF','NE'],'loaded')
 if Path('../PN_tray.npz').is_file():check(['PN','PS','PF','PE'],'loadedP')

