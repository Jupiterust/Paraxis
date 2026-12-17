from make4 import *
from itertools import combinations
from pathlib import Path
def pair():
 p=g.block(-8.85,-3.45,.32,17.70,6.90,.60)
 z=g.block(-8.85,-3.52,0,17.70,6.97,.24)
 for x in [-5.5,5.5]:
  p=g.cut(p,g.union(g.cyl(2.01,.30,.65,x,0),g.block(x-2.01,0,.30,4.02,4,.65)))
  z=g.cut(z,g.cyl(2.33,-.1,.45,x,0))
  c=lambda r:g.cyl(r,.72,4,x-2,-3.52,(1,0,0))
  ring=g.cut(c(.72),c(.48))
  ring=g.cut(g.cut(ring,g.block(x-3,-3.52,-.5,6,2,3)),g.block(x-3,-5,.72,6,3,2))
  z=g.union(z,ring)
  z=g.union(z,g.block(x-2,-4.24,.72,4,.24,.68))
 return simple(p),simple(z)
def build():
 out={}
 p,z=pair()
 for b in angles:
  for k,y in zip(A,stations):
   t=16.15-(.8 if strong(k[-1],b)else 0)
   tsgn=1 if b==110 else -1
   d=1 if k[0]=='L' else -1
   m=xf(np.diag([d*tsgn,d,tsgn]),[72,y,tsgn*t])
   for name,v in [('key',p),('shoe',z)]:out[f'{name}_{k}_{b}']=g.tx(g.tx(v,m),orient(b))
 return out
if __name__=='__main__':
 out=build()
 save('retain',list(out.values()))
 rows=[];new={}
 for (k,v),q in zip(out.items(),get('retain.step'),strict=True):
  assert valid(q)[:2]==(1,True)
  V,x,y,z=precision(q)
  assert abs(V-precision(v)[0])<1e-6
  rows.append(dict(id=k,g=V*.00785,V=V,x=x,y=y,z=z));new[k]=q
 out10('retain.csv',rows)
 old=sum(float(q['g']) for q in readcsv(C/'massI.csv') if q['key'].startswith(('clip','washer')))
 print('mass,old,delta',sum(q['g'] for q in rows),old,sum(q['g'] for q in rows)-old,flush=True)
 src={r['id']:v for r,v in zip(readcsv(C/'readI.csv'),get(C/'L03I.step'),strict=True)if not r['id'].startswith(('clip','washer'))}
 dst={**new,**src}
 boxes={k:np.array(g.box(v)).reshape(2,3)for k,v in dst.items()}
 hits=[]
 for j,k in combinations(dst,2):
  if j not in new:continue
  a,b=boxes[j],boxes[k]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-4:continue
  hits.append(dict(a=j,b=k,V=common6(dst[j],dst[k])))
 out10('contact.csv',hits);print(len(hits),max(hits,key=lambda r:r['V']))
 assert max(r['V'] for r in hits)<1e-6
