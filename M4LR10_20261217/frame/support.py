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
 Y=[];D=[];G=[];A=[];W=[];T=[];L=[]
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
   if lim:D.append(M);G.append(lim-h);L.append((ang,y));Y.append(np.r_[e,np.cross(q,e)/100])
 sol=np.linalg.lstsq(A,T,rcond=None)[0]
 return np.array(D),np.array(G),np.array(L),sol,np.array(Y)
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
