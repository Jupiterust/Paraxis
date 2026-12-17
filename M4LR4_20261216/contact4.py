from make4 import *
from itertools import combinations
from fitL import model
d={**get4(),**top()}
a={k:np.array(g.box(q)).reshape(2,3)for k,q in d.items()}
out=[]
for j,k in combinations(a,2):
 r=max(max(a[j][0]-a[k][1]),max(a[k][0]-a[j][1]))
 if r<=1e-5:
  hit=common6(d[j],d[k])
  out.append(dict(a=j,b=k,hit=hit))
out10('touch.csv',out)
print(len(out),max(out,key=lambda t:t['hit']),flush=True)
pr={}
for b in angles:
 for key,y in zip(A,stations):
  z=16.15-(.8 if strong(key[1],b)else 0)
  ix=f'_{key}_{b}'
  pr['key'+ix]=box(b,63.15,y-(10.45 if key[0]=='L' else 3.45),z if b==110 else -z-.92,17.7,13.9,.92)
  pr['bit'+ix]=disk(b,72,y,z+.92 if b==110 else -z-24.92,24,2.1)
  for i,n in enumerate(rads):
   pr['pull'+ix+'_'+str(i)]=disk(b,n,y,-59 if b==110 else z+.10,58.9-z,3.5)
dest={**get4(),**create()};aa={k:np.array(g.box(q)).reshape(2,3)for k,q in dest.items()}
out=[];cache={}
for j,q in pr.items():
 lo,hi=np.array(g.box(q)).reshape(2,3)
 w=obj(model(q),np.eye(4))
 for k,v in aa.items():
  if k.split('_')[1:3]==j.split('_')[1:3] and k.split('_')[0] in ['pin','washer','key','bolt','sleeve']:continue
  sep=max(max(lo-v[1]),max(v[0]-hi))
  if sep>6:continue
  if k not in cache:cache[k]=obj(model(dest[k]),np.eye(4))
  z=gap(cache[k],w)[0]
  out.append(dict(check=j,k=k,d=z,hit=common6(q,dest[k]) if z<=1e-6 else 0))
out10('clear.csv',out)
for t in ['pull','key','bit']:
 r=[v for v in out if v['check'].startswith(t)]
 print(len(r),min(r,key=lambda q:q['d']),max(r,key=lambda q:q['hit']),flush=True)

