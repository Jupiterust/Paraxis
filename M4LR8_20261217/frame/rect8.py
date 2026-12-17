from make4 import *
from itertools import combinations
from pathlib import Path
def light(p,Y,D,Z):
 a=g.block(-1.55,Y-.65,-.1,3.10,D+1.30,1.2)
 a=g.union(a,g.block(-2.2,Y,-.1,4.4,D,1.2))
 for i in (-1.55,1.55):
  for j in (Y,Y+D):a=g.union(a,g.cyl(.65,-.1,1.2,i,j))
 return g.cut(p,a)
def pair():
 p=light(g.block(-8.65,-3.04,.29,17.30,7.49,.68),-1.47,3.96,.68)
 z=light(g.block(-8.65,-3.20,0,17.30,6.70,.25),-1.55,3.4,.25)
 for x in [-5.5,5.5]:
  # Backing pads on both rails, effective width 1.5; full bearing support to the outside of the slot.
  for x0 in (x-3.06,x+2.34):z=g.union(z,g.block(x0,-1.15,.24,.72,2.3,.03))
  p=g.cut(p,g.union(g.cyl(1.995,.28,.70,x,0),g.block(x-1.995,0,.28,3.99,5,.70)))
  z=g.cut(z,g.cyl(2.285,-.1,.45,x,0))
  c=lambda r:g.cyl(r,.97,6,x-3,-3.20,(1,0,0))
  ring=g.cut(c(.97),c(.72))
  ring=g.cut(g.cut(ring,g.block(x-3.5,-3.20,-.5,7,2,3)),g.block(x-3.5,-5,.97,7,3,2))
  z=g.union(z,ring)
  z=g.union(z,g.block(x-3,-4.17,.97,6,.25,.47))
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
 save('rect',list(out.values()))
 rows=[];new={}
 for (k,v),q in zip(out.items(),get('rect.step'),strict=True):
  assert valid(q)[:2]==(1,True)
  V,x,y,z=precision(q)
  assert abs(V-precision(v)[0])<1e-6
  rows.append(dict(id=k,g=V*.00785,V=V,x=x,y=y,z=z));new[k]=q
 out10('rect.csv',rows)
 old=sum(float(q['g']) for q in readcsv('E:/Paraxis/M4LR7_20261217/frame/retain.csv'))
 print('mass,old,delta',sum(q['g'] for q in rows),old,sum(q['g'] for q in rows)-old,flush=True)
 src={r['id']:v for r,v in zip(readcsv(C/'readI.csv'),get(C/'L03I.step'),strict=True)if not r['id'].startswith(('clip','washer'))}
 e=Path('E:/Paraxis/M4LR7_20261217')
 src={r['id']:v for r,v in zip(readcsv(e/'L07A_E0.csv'),get(e/'L07A_E0.step'),strict=True) if r['id'] not in new}
 assert len(src)==473
 dst={**new,**src}
 boxes={k:np.array(g.box(v)).reshape(2,3)for k,v in dst.items()}
 hits=[]
 for j,k in combinations(dst,2):
  if j not in new:continue
  a,b=boxes[j],boxes[k]
  if max(max(a[0]-b[1]),max(b[0]-a[1]))>1e-4:continue
  hits.append(dict(a=j,b=k,V=common6(dst[j],dst[k])))
 out10('rect_contact.csv',hits);print(len(hits),max(hits,key=lambda r:r['V']))
 assert max(r['V'] for r in hits)<1e-6


