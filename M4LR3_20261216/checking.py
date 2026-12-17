from body3 import *
from itertools import combinations
from fitL import model
f=reload('I')
d={**f,**rack()}
a={k:np.array(g.box(q)).reshape(2,3)for k,q in d.items()}
out=[]
for j,k in combinations(a,2):
 r=max(max(a[j][0]-a[k][1]),max(a[k][0]-a[j][1]))
 if r<=1e-5:
  hit=common6(d[j],d[k])
  out.append(dict(a=j,b=k,hit=hit))
out10('Itouch.csv',out)
print(len(out),max(out,key=lambda t:t['hit']),flush=True)
pr={}
for b in angles:
 for key,y in zip(A,stations):
  for i,n in enumerate(rads):
   ix=f'_{key}_{b}_{i}'
   off=.8 if strong(key[1],b) else 0
   pr['pull'+ix]=disk(b,n,y,-59 if b==110 else 16.25-off,42.75+off,3.5)
   pr['clip'+ix]=box(b,n-3.5,y-(10.5 if key[0]=='L' else 3.5),16.46-off if b==110 else -17.08+off,7,14,.62)
   pr['pad'+ix]=disk(b,n,y,16.15-off if b==110 else -26,9.85+off,3.5)
dest={**f,**create()};aa={k:np.array(g.box(q)).reshape(2,3)for k,q in dest.items()}
out=[]
cache={}
for j,q in pr.items():
 lo,hi=np.array(g.box(q)).reshape(2,3)
 w=obj(model(q),np.eye(4))
 for k,v in aa.items():
  if k.split('_')[1:]==j.split('_')[1:]:continue
  sep=max(max(lo-v[1]),max(v[0]-hi))
  if sep>5:continue
  if k not in cache:cache[k]=obj(model(dest[k]),np.eye(4))
  z=gap(cache[k],w)[0]
  out.append(dict(check=j,k=k,d=z,hit=common6(q,dest[k]) if z<=1e-6 else 0))
out10('Iclear.csv',out)
for t in ['pull','clip','pad']:
 r=[v for v in out if v['check'].startswith(t)]
 print(len(r),min(r,key=lambda q:q['d']),max(r,key=lambda q:q['hit']),flush=True)

