from cad4 import *
from probe4 import pack
a=pack(build4());a['support']=g.read('support.step')
mods={k:fmodel(g.mesh(v)) for k,v in a.items()};rows=[]
for n,t in scenes.items():
 for side in 'LR':
  d=transforms(t,side,a);ob={k:obj(mods[k],v) for k,v in d.items() if k in mods}
  for m in range(1,5):
   v=obj(mods['support'],d['R'+str(m)])
   for k,b in ob.items():
    if k=='R'+str(m):continue
    y,_=gap(v,b)
    rows.append(dict(scene=n,side=side,m=m,key=k,d=y))
   ob['f'+str(m)]=v
write4("rearcheck.csv",rows);print(len(rows),min(rows,key=lambda r:r['d']),min((r for r in rows if r['key'][0] in 'ABCDH'),key=lambda r:r['d']))
