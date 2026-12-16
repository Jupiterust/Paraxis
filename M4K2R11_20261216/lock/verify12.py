from lock12 import *
from math import acos,asin,degrees,atan2
def common(u,v):return common6(u,v)if near(u,v)else 0.
out=[];rows=[]
for n in ['Loose12','Lock12']:
 a=get(n+'.step')
 for i,j in combinations(range(len(a)),2):
  if not near(a[i],a[j]):continue
  v=common6(a[i],a[j]);out.append(dict(n=n,i=i,j=j,v=v))
  if v>1e-6:print('collision',i,j,v)
 for j in range(6):
  q=a[22+j]
  for d in [-.1,0,.1]:
   c=g.tx(q,xf(np.eye(3),[0,d,0]))
   for i in [3+2*j,14,15]:
    v=common(c,a[i])
    rows.append(dict(n=n,j=j,d=d,i=i,v=v,gap=g.dist(c,a[i])))
    if v>1e-6:print('clash',j,d,i,v)
 print(n,len(out),min(r['gap'] for r in rows if r['n']==n and r['d']==0),flush=True)
out10('pairs.csv',out);out10('fit.csv',rows)
assert max(x['v']for x in out+rows)<1e-6

