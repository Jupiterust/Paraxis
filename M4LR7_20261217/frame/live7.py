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
settle=[];real=[]
for label in ['original','both','soft','mu02','mu05','P3']:
 a=np.load('../'+label+'_tray.npz');x=a['X'];u=a['D'].reshape(len(x),6,-1)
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
  zdir=[];rad=[];fixed=[];backup=[];slide=[]
  for R,z,lim,ang,y in obs:
   d0=R@M-z
   if lim:rad.append(lim-.03+d0);zdir.append(R[2])
   elif y>0:slide.append(d0)
   elif ang==110:fixed.append(d0)
   else:backup.append(d0)
  dz=np.array(zdir);G=np.array(rad)
  # Downward-only rigid translation. Reserved (-.03) and nominal first contacts.
  for db in [0,.03]:
   dist=(G+db)/np.where(dz>0,dz,np.nan)[:,None]
   drop=np.nanmin(dist,axis=0)
   resid=G+db-dz[:,None]*drop[None,:]
   if min(drop)>=0:assert abs(resid.min(0)).max()<1e-12
   for flip in [0,1]:
    ix=a['flip']==flip
    settle.append(dict(label=label,flip=flip,dt=dt,reserve=.03-db,drop_min=drop[ix].min(),drop_max=drop[ix].max(),nominal_min_after_drop=(resid[:,ix]+.03-db).min(),unfit=(drop[ix]<0).sum()))
  for flip in [0,1]:
   ix=a['flip']==flip
   for sign in [-1,1]:
    def shoulder(ang0):
     values=[]
     n=np.r_[cos(radians(ang0)),0,sin(radians(ang0))];t=np.cross(n,e)
     A=6.16 if ang0==110 else 6.40
     p=n*72+(-88-sign*6)*e
     j=np.linalg.norm(x-p,axis=1).argmin()
     assert np.linalg.norm(x[j]-p)<1e-7
     for n0,s0 in ([(74.75,-1),(74.75,1)] if ang0==110 else [(63,1),(74,1)]):
      for h,r in product([n0,n0+7.5],[12.58,13.33]):
       off=n*(h-72)+t*(r*s0)
       # claw face is shifted axially by -(A-6)*sign relative to the beam surface
       q=p+off-O-e*sign*(A-6)
       values.append(sign*(e@(shift(q)@M+23e-6*dt*q[:,None]-shift(off)@u[j])))
     return np.array(values)
    h1,h2=shoulder(110),shoulder(170)
    late=.22-h1.min(0)
    now=.10-h1.max(0)
    bkp=.34-h2.max(0)-late
    # At the free end the full axial registration interval includes zero and both travel extremes
    fit0=.90-abs(dt)*23e-6-np.maximum(abs(np.array(slide)+sign*late),abs(np.array(slide))).max(0)
    real.append(dict(label=label,dt=dt,flip=flip,sign=sign,first=now[ix].min(),latest=late[ix].max(),bkp=bkp[ix].min(),fit0=fit0[ix].min()))
    m=.22-(np.array(fixed)*sign).max(0)
    back=.34-(np.array(backup)*sign).max(0)-m
    overlap=.90-abs(np.array(slide)+sign*m).max(0)
    r=np.min(rad,axis=0)[ix];f=.10-abs(np.array(fixed)).max(0)[ix]
    out.append(dict(label=label,flip=flip,dt=dt,sign=sign,rad=r.min(),miss=(r<0).sum(),fixed=f.min(),backup=back[ix].min(),overlap=overlap[ix].min(),id=a['ix'][ix][r.argmin()]))
 for dt in [-60,-40,0,40,60]:fit(dt)
wr('thermal_now',out);wr('settle',settle)
for dt in [-60,-40,0,40,60]:
 s=[t for t in out if t['label']=='both' and t['dt']==dt]
 print(dt,*[round(min(t[k]for t in s),6) for k in ['rad','fixed','backup','overlap']],sum(t['miss'] for t in s)//2)

wr('real',real)
for k in ['first','bkp','fit0','latest']:
 print(k,(min if k!='latest' else max)(real,key=lambda i:i[k]))
for k in ['rad','fixed','backup','overlap']:print(k,min(out,key=lambda i:i[k]))
for db in [0,.03]:
 z=[i for i in settle if i['reserve']==db]
 print(db,min(i['drop_min']for i in z),max(i['drop_max']for i in z),sum(i['unfit']for i in z))
