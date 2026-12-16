from belt4 import *
from testfit import fixed,trans
r={k+j+str(i):fmodel(g.mesh(fn(j,i))) for j in 'CD' for i in (2,3) for k,fn in [('A',mkSlave),('B',mk4)]}
for i in range(1,5):r['M%d_2'%i]=fmodel(np.vstack([np.load(K3/('part%d.npy'%k))for k in [1,2]]))
out=[]
for scene,t in scenes.items():
 for side in 'LR':
  d=trans(t,side)
  ob={k:obj(v,d[k])for k,v in r.items()}
  for k,a in ob.items():
   if k[0]!='B':continue
   for l,b in ob.items():
    if l[0]=='B' and l<=k:continue
    distance,_=gap(a,b)
    out.append(dict(a=k,b=l,d=distance,scene=scene,side=side))
g.out=Path.cwd();g.put('beltnear.csv',out)
for k,l in sorted(set((v['a'],v['b']) for v in out)):
 d=min(v['d'] for v in out if v['a']==k and v['b']==l)
 if d<4: print(k,l,d,flush=True)



