from collections import Counter,defaultdict
import csv,numpy as np
from pathlib import Path
from itertools import product
def rd(k):return list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
def save(name,rows):
 with open(name+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
# Re-evaluate forces and jump energy from the piecewise active sets, independently of the sampled solutions.
events=defaultdict(list)
for row in rd('warmEvents'):
 events[row['tag'],float(row['pad']),int(row['ix']),int(row['mirror'])].append(row)
init={(r['tag'],float(r['pad']),int(r['ix']),int(r['mirror'])):r for r in rd('warmPath')}
samples=rd('frame/sample')
steps=rd('frame/step')
order={(r['tag'],float(r['h']),int(r['ix']),int(float(r['flip']))):r for r in rd('frame/order')}
out=[];cmp=[]
from functools import lru_cache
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
for tag in ['RN','RS','RF','RE']:
 d=np.load(tag+'_tray.npz');B,C,h,pad=planes(d);coeff.cache_clear()
 for g in [0.,.07,.08]:
  T=np.arange(-60,11);D=C[:,None,:]+h[:,None,None]*T[None,:,None]+g*pad[:,None,None]
  Q=np.zeros((5,71,104))
  for j in range(104):
   key=(tag,g,d['ix'][j],int(d['flip'][j]));seq=events[key]
   masks=[r['before']for r in seq]+[seq[-1]['after'] if seq else init[key]['initial']]
   tp=[float(r['temp'])for r in seq];ind=np.searchsorted(tp,T)
   for m,a in enumerate(masks):
    act,b,H=coeff(bytes.fromhex(a));ii=ind==m
    Q[:,ii,j]=b[:,None]+H@D[act,:,j][:,ii]
   s=[r for r in seq if r['was']!=r['now']]
   path='>'.join([init[key]['start']]+[r['now']for r in s])
   out.append(dict(tag=tag,pad=g,ix=key[2],mirror=key[3],path=path,sampled=order[key]['path'],span=float(s[1]['temp'])-float(s[0]['temp']) if len(s)>1 else ''))
  x=np.einsum('ij,jkl->ikl',B,Q)
  P=1000*np.maximum(-D-x,0)
  balance=abs(np.einsum('ji,jkl->ikl',B,P)+F[:,None,None]).max()
  assert balance<1e-6
  err=0;pos=0
  for t in [-60,-50,-40,-20,-10,0,10]:
   y=[s for s in samples if s['tag']==tag and float(s['h'])==g and int(s['t'])==t]
   fields=lambda names:np.array([[float(r[k])for k in names]for r in y]).T
   err=max(err,abs(P[:,t+60].reshape(4,16,104).sum(1)-fields('ABCD')).max())
   pos=max(pos,abs(Q[:,t+60]-fields(['x','z','rx100','ry100','rz100'])).max())
  assert err<1e-7 and pos<1e-8
  for delta in [1,5,15,60]:
   df=x[:,delta:]-x[:,:-delta]
   p1=P[:,delta:];pi=1000*np.maximum(-D[:,delta:]-x[:,:-delta],0)
   # final spring force gives external work, without subtracting gravity potentials
   e=((pi-p1)*(pi+p1)/2000-p1*df).sum(0)
   cap=(np.sqrt(np.maximum(e,0)*2000)+p1.max(0)).max(1)
   a=[s for s in steps if s['tag']==tag and float(s['h'])==g and int(s['step'])==delta]
   boundErr=abs(cap-[float(s['upper'])for s in a]).max()
   assert boundErr<1e-6 and e.min()>-1e-9
   cmp.append(dict(tag=tag,h=g,step=delta,balance=balance,pose=pos,reaction=err,capError=boundErr,capMax=max(cap),count=int(e.size)))
save('warmAudit',cmp);save('warmSequence',out)
print(Counter((r['path'],r['sampled'])for r in out))
print(sum(r['count']for r in cmp),*[max(r[k]for r in cmp)for k in ['balance','pose','reaction','capError']])
