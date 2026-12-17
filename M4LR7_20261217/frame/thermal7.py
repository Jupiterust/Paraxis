import numpy as np
from itertools import product
from pathlib import Path
def shift(q):
 a,b,c=q
 return np.c_[np.eye(3),[[0,c,-b],[-c,0,a],[b,-a,0]]]
def wr(k,rows):
 import csv
 with open(k+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

from math import cos,sin,radians
out=[]
for label in ['12nom','15nom','12drag15','12soft','12flex']:
 a=np.load('E:/Paraxis/M4LR6_20261216/'+label+'.npz');x=a['X'];u=a['D'].reshape(len(x),6,-1)
 O=np.r_[0.,-88,0];e=np.r_[0.,1,0]
 def fit(dt):
  A=[];target=[];obs=[]
  for ang,y,s1,s2,s3 in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
   n=np.r_[cos(radians(ang)),0,sin(radians(ang))];t=np.cross(n,e)
   p=n*72+(y+s2*6)*e;j=np.linalg.norm(x-p,axis=1).argmin()
   assert np.linalg.norm(x[j]-p)<1e-7
   off=n*(11*s1)+t*(13*s3);q=p+off-O
   z=shift(off)[:3]@u[j]-np.outer(q,np.full(u.shape[-1],23e-6*dt))
   for r,wt,lim in [(s1*n,1,.180),(s3*t,10,.065 if y<0 else .10),(e,4 if y<0 else 0,0)]:
    A.append(r@shift(q)[:3]*wt);target.append(r@z*wt);obs.append((r@shift(q)[:3],r@z,lim,ang,y))
  M=np.linalg.solve(np.array(A).T@A,np.array(A).T@target)
  rad=[];fixed=[];backup=[];slide=[]
  for R,z,lim,ang,y in obs:
   d0=R@M-z
   if lim:rad.append(lim-.03+d0)
   elif y>0:slide.append(d0)
   elif ang==110:fixed.append(d0)
   else:backup.append(d0)
  for flip in [0,1]:
   ix=a['flip']==flip
   for sign in [-1,1]:
    m=.22-(np.array(fixed)*sign).max(0)
    back=.34-(np.array(backup)*sign).max(0)-m
    overlap=.90-abs(np.array(slide)+sign*m).max(0)
    r=np.min(rad,axis=0)[ix];f=.10-abs(np.array(fixed)).max(0)[ix]
    out.append(dict(label=label,flip=flip,dt=dt,sign=sign,rad=r.min(),miss=(r<0).sum(),fixed=f.min(),backup=back[ix].min(),overlap=overlap[ix].min(),id=a['ix'][ix][r.argmin()]))
 for dt in [-60,-40,0,40,60]:fit(dt)
wr('thermal',out)
for dt in [-60,-40,0,40,60]:
 s=[t for t in out if t['label']=='12nom' and t['dt']==dt]
 print(dt,*[round(min(t[k]for t in s),6) for k in ['rad','fixed','backup','overlap']],sum(t['miss'] for t in s)//2)
