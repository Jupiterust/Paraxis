"""A1. Frictionless five-coordinate, 64 unilateral spring continuation at fixed archived load."""
import numpy as np, csv
from itertools import product
from functools import lru_cache
from pathlib import Path
def save(name,rows):
 with open(name+'.csv','w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def planes(a):
 x=a['X'];d=a['D'].reshape(-1,6,104)
 e=np.array([0,1.,0]);B=[];c=[];h=[];extra=[]
 for ang,side,ss,j,k in product([110,170],[-1,1],[-1,1],[-1,1],[-1,1]):
  n=np.array([np.cos(np.deg2rad(ang)),0.,np.sin(np.deg2rad(ang))]);t=np.cross(n,e)
  center=72*n+(side*88+6*j)*e
  l=np.argmin(np.linalg.norm(x-center,axis=1));assert np.linalg.norm(x[l]-center)<1e-7
  off=11*ss*n+13*k*t-j*e;v=center+off+88*e
  u=d[l,:3].T+np.cross(d[l,3:].T,off)
  for r,lim in [(ss*n,.18),(k*t,.065 if side<0 else .1)]:
   B.append(np.r_[r[[0,2]],np.cross(v,r)/100])
   c.append(lim-u@r);h.append(23e-6*(v@r+lim));extra.append(1 if ang==110 else 0)
 return tuple(map(np.array,(B,c,h,extra)))
F=-6.934317*np.array([0,1,87.855175/100,1.768956/100,0])
@lru_cache(None)
def coeff(mask):
 ix=np.unpackbits(np.frombuffer(mask,dtype='uint8')).astype(bool)
 A=B[ix]
 if np.linalg.matrix_rank(A)<5:return None
 H=np.linalg.inv(A.T@A)
 return ix,H@(F/1000),-H@A.T
def solve(o,temp,guess):
 g=o+h*temp
 # regularized damped Newton start for a previously unseen contact set
 x=guess.copy()
 for reg in (1.e-3,1.e-5,1.e-7,0.):
  for it in range(100):
   r=g+B@x;H=B[r<0];q=np.minimum(0,r)
   grad=B.T@q-F/1000+reg*x
   if np.max(abs(grad))<1e-11:break
   p=np.linalg.solve(H.T@H+np.eye(5)*reg,-grad)
   s=1.
   for j in range(42):
    dq=np.minimum(r+s*(B@p),0)-q
    if dq@(q+dq*.5)+s*p@(reg*(x+.5*s*p)-F/1000)<=1.e-5*s*grad@p:break
    s*=.5
   x+=s*p
  else:raise ArithmeticError('initialization')
 return np.packbits(g+B@x<0).tobytes()
def trace(o):
 stack=[(-60.,10.)];seq=[]
 while stack:
  low,high=stack.pop()
  if high-low<1e-8:continue
  assert len(seq)<256
  mid=low+.513*(high-low);g=o+h*mid
  mask=cache.get(round(mid))
  seen=set()
  while True:
   if mask is None or mask in seen or coeff(mask) is None:mask=solve(o,mid,np.zeros(5))
   assert mask not in seen
   seen.add(mask)
   ind,b,D=coeff(mask)
   x=b+D@g[ind];res=g+B@x
   if max(np.where(ind,res,-res))<1e-11:break
   mask=np.packbits(res<0).tobytes()
  cache[round(mid)]=mask
  v=D@h[ind];dr=h+B@v
  sign=1.-2*ind;sl=sign*dr
  z=sl>1e-13;lo=max(-60.,mid+np.max(-sign[z]*res[z]/sl[z],initial=-100))
  z=sl< -1e-13;hi=min(10.,mid+np.min(-sign[z]*res[z]/sl[z],initial=100))
  assert hi-lo>1e-10 and lo<=mid+1e-8 and hi>=mid-1e-8
  seq.append((lo,hi,x-mid*v,v,ind,dr))
  stack.extend([(low,lo),(hi,high)])
 return sorted(seq,key=lambda t:t[0])
def fmt(ind):return ''.join(L for L,v in zip('ABCD',ind.reshape(4,16)) if v.any())
rows=[];events=[];ends=[]
for tag in ('RN','RS','RF','RE'):
 a=np.load(tag+'_tray.npz');B,C,h,extra=planes(a)
 coeff.cache_clear()
 for pad in (.065,.068,.069,.070,.071,.072,.073,.074,.075,.076,.077,.078,.079,.08):
  cache={}
  for j in range(104):
   o=C[:,j]+pad*extra
   path=trace(o)
   data=dict(tag=tag,ix=a['ix'][j],mirror=int(a['flip'][j]),pad=pad)
   err=0.;join=0.;slope=0.;switch=0;fixed=0;span=0.
   for m,(lo,hi,x,v,ind,dr) in enumerate(path):
    assert abs(lo-(-60 if not m else path[m-1][1]))<2e-8
    for t in (lo,hi):
     delta=o+h*t+B@(x+t*v)
     assert np.max(np.where(ind,delta,-delta))<1e-9
     P=1000*np.maximum(-delta,0)
     err=max(err,np.max(abs(B.T@P+F)))
     if t in (-60.,10.):ends.append(dict(**data,temp=t,**dict(zip('ABCD',P.reshape(4,16).sum(1)))))
    if fmt(ind)!='ABCD':span+=hi-lo
    if m:
     _,_,x0,v0,ind0,s0=path[m-1]
     join=max(join,np.max(abs(x-x0+lo*(v-v0))))
     new=ind&~ind0
     rate=max(0.,np.max(-s0[new],initial=0.))
     slope=max(slope,rate)
     if fmt(ind)!=fmt(ind0):switch+=1
     events.append(dict(**data,temp=lo,was=fmt(ind0),now=fmt(ind),before=np.packbits(ind0).tobytes().hex(),after=np.packbits(ind).tobytes().hex(),rate=rate))
   assert err<1e-6 and join<1e-6 and abs(path[-1][1]-10)<1e-8
   rows.append(dict(**data,initial=np.packbits(path[0][4]).tobytes().hex(),segments=len(path),station_changes=switch,start=fmt(path[0][4]),end=fmt(ind),short_K=span,rate=slope,err=err,jump=join))
  r=rows[-104:];print(tag,pad,sum(q['segments']for q in r),sum(q['station_changes']for q in r),max(q['short_K']for q in r),max(q['rate']for q in r),flush=True)
res=[]
for g in sorted(set(r['pad']for r in rows)):
 t=[a for a in rows if a['pad']==g]
 d=[a for a in ends if a['pad']==g]
 res.append(dict(h=g,count=len(t),three=sum(a['short_K']>1e-5 for a in t),maxK=max(a['short_K']for a in t),rate=max(a['rate']for a in t),events=sum(a['station_changes']for a in t),balance=max(a['err']for a in t),jump=max(a['jump']for a in t),endMinimum=min(min(a[k]for k in 'ABCD')for a in d)))
save('warmTrial',res)
