from finalcad import *
from itertools import combinations
from fitL import model
f=dict(zip([r['id']for r in readcsv('readM.csv')],get('L02M.step'),strict=True))
d={**f,**kit()}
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
  for i,n in enumerate(rads):
   ix=f'_{key}_{b}_{i}'
   pr['pull'+ix]=disk(b,n,y,-59 if b==110 else 16.25,42.75,3.5)
   # assembly on +t for 110 clip opens toward +Y => extract toward -Y
   pr['clip'+ix]=box(b,n-3.5,y-(10.5 if b==110 else 3.5),16.46 if b==110 else -17.08,7,14,.62)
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
out10('clear.csv',out)
for t in ['pull','clip']:
 r=[v for v in out if v['check'].startswith(t)]
 print(len(r),min(r,key=lambda q:q['d']),max(r,key=lambda q:q['hit']),flush=True)

