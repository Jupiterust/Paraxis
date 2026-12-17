from model6 import *
from math import cos,sin,radians
out=[]
for label in ['12nom','15nom','12drag15','12soft','12flex']:
 a=np.load(label+'.npz');x=a['X'];u=a['D'].reshape(len(x),6,-1)
 O=np.r_[0.,-88,0];e=np.r_[0.,1,0]
 def fit(dt):
  A=[];target=[];obs=[]
  for ang,y,s1,s2,s3 in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
   n=np.r_[cos(radians(ang)),0,sin(radians(ang))];t=np.cross(n,e)
   p=n*72+(y+s2*6)*e;j=np.linalg.norm(x-p,axis=1).argmin()
   assert np.linalg.norm(x[j]-p)<1e-7
   off=n*(11*s1)+t*(13*s3);q=p+off-O
   z=shift(off)[:3]@u[j]-np.outer(q,np.full(u.shape[-1],23e-6*dt))
   for r,wt,lim in [(s1*n,1,.135),(s3*t,3.8,.065 if y<0 else .10),(e,4 if y<0 else 0,0)]:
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
M=rd('L06M_E0');U0=rd('L06U_E0')
pre=rd(str(prev5/'L05I_E0'))
p=sum(float(i['g'] or 0)for i in pre)-109.87528411650112
t=rd('results');rows=[]
for tag,asm,mask in [('M',M,'12'),('U',U0,'15')]:
 delta=sum(float(x['change_g'])for x in asm)
 pins=sum(float(x['g']) for x in rd('lock/retain'));tray=sum(float(x['g'])for x in rd('tray/guide'))
 chassis=sum(float(x['g']or 0)for x in pre if not x['id'].startswith(('bay_','shoe','key')))+pins-109.87528411650112
 hubs={x['id']:x for x in rd('hub/J6')+(rd('hub/J6R')if tag=='M' else [])}
 extra=sum(float(x['net_g']) for x in hubs.values())
 assert abs(chassis+tray+extra-p-delta)<1e-6
 print(tag,'frame tray hub net',chassis,tray,extra,p+delta)
 plate0=rd(str(d/'motor/mapP3'))
 for key in ['stock','four','all']+[a+b for a,b in product(mot[:4],mot[4:])]:
  keys={'stock':'','four':'L1R2L4R3','all':''.join(mot)}.get(key,key)
  c=sum(float(a['grams_saved'])for a in plate0 if a['T']in keys)
  ss=[i for i in t if i['board']==key and i['mask']==mask and i['tag']=='nom']
  m=p+delta-c
  rows.append(dict(tag=tag,key=key,frame=chassis,tray=tray,hub_delta=extra,credit=c,net=m,**{'m'+str(w):651.4067310517646-m-4*(w-210)for w in [210,220,230,250]},**{k:max([float(i[k])for i in ss],default='')for k in ['E','F','de','df','dw']}))
wr('budget',rows)


