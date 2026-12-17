from make4 import *
from itertools import combinations
from pathlib import Path
def light(p,Y,D,Z):
 a=g.block(-1.55,Y-.65,-.1,3.10,D+1.30,1.4)
 a=g.union(a,g.block(-2.2,Y,-.1,4.4,D,1.4))
 for i in (-1.55,1.55):
  for j in (Y,Y+D):a=g.union(a,g.cyl(.65,-.1,1.4,i,j))
 return g.cut(p,a)
def pair():
 p=light(g.block(-8.65,-3.04,.29,17.30,6.49,.88),-1.47,3.40,.88)
 z=light(g.block(-8.65,-3.20,0,17.30,6.70,.25),-1.55,3.4,.25)
 for x in [-5.5,5.5]:
  # Raised annular seat relieved at its inner edge to avoid unsupported lip loading.
  z=g.union(z,g.cut(g.cyl(2.685,.24,.025,x,0),g.cyl(2.375,.23,.05,x,0)))
  p=g.cut(p,g.union(g.cyl(1.935,.28,.90,x,0),g.block(x-1.935,0,.28,3.87,5,.90)))
  z=g.cut(z,g.cyl(2.295,-.1,.45,x,0))
  c=lambda r:g.cyl(r,1.17,6,x-3,-3.20,(1,0,0))
  ring=g.cut(c(1.17),c(.92))
  ring=g.cut(g.cut(ring,g.block(x-3.5,-3.20,-.5,7,2,3)),g.block(x-3.5,-5,1.17,7,3,2))
  z=g.union(z,ring)
  z=g.union(z,g.block(x-3,-4.37,1.17,6,.25,.47))
 return simple(p),simple(z)
def build():
 out={}
 p,z=pair()
 for b in angles:
  for k,y in zip(A,stations):
   heavy=strong(k[-1],b)
   off=.8 if heavy else 0
   bore=1 if heavy else 1.5
   for i,x in enumerate(rads):
    def cylinder(r,l,u):return g.cyl(r,l,u-l,x,y)
    pin=g.union(cylinder(2.25,-16.25+off,18.15-off),cylinder(3.5,-17.75+off,-16.25+off))
    pin=g.cut(g.cut(pin,cylinder(bore,-18,19)),g.cut(cylinder(2.6,16.42-off,17.34-off),cylinder(1.89,16.32-off,17.44-off)))
    if b==170:pin=g.tx(pin,xf(np.diag([1.,-1.,-1.]),[0,2*y,0]))
    out[f'pin_{k}_{b}_{i}']=g.tx(simple(pin),orient(b))
   t=16.15-(.8 if strong(k[-1],b)else 0)
   tsgn=1 if b==110 else -1
   d=1 if k[0]=='L' else -1
   m=xf(np.diag([d*tsgn,d,tsgn]),[72,y,tsgn*t])
   for name,v in [('key',p),('shoe',z)]:out[f'{name}_{k}_{b}']=g.tx(g.tx(v,m),orient(b))
 return out
if __name__=='__main__':
 out=build()
 save('retain',list(out.values()))
 rows=[];new={};dv=[]
 for (k,v),q in zip(out.items(),get('retain.step'),strict=True):
  assert valid(q)[:2]==(1,True)
  V,x,y,z=precision(q)
  dv.append(abs(V-precision(v)[0]));assert dv[-1]<1e-6
  rows.append(dict(id=k,V=V,g=V*.00785));new[k]=q
 ref=readcsv('E:/Paraxis/M4LR11_20261217/frame/retain.csv')
 assert [r['id'] for r in rows]==[r['id'] for r in ref] and len(rows)==64
 out10('retain.csv',rows)
 print('max_dV',max(dv),flush=True)
 masses=[]
 for group in ('pin','key','shoe',''):
  mass=lambda data:sum(float(q['V'])*.00785 for q in data if q['id'].startswith(group) and q['id'] in new)
  m10=mass(readcsv('E:/Paraxis/M4LR10_20261217/L10R_E0.csv'))
  m11=mass(ref);m12=mass(readcsv('E:/Paraxis/M4LR12_20261217/frame/retain.csv'));m13=mass(rows)
  masses.append(dict(group=group or 'all',g10=m10,g11=m11,g12=m12,g13=m13,delta12=m13-m12,delta11=m13-m11))
 out10('mass.csv',masses)
 old=sum(float(q['V'])*.00785 for q in readcsv('E:/Paraxis/M4LR12_20261217/L12S_E0.csv') if q['id'] in new)
 print('mass,old,delta',sum(q['g'] for q in rows),old,sum(q['g'] for q in rows)-old,flush=True)
 e=Path('E:/Paraxis/M4LR12_20261217')
 src={r['id']:v for r,v in zip(readcsv(e/'L12S_E0.csv'),get(e/'L12S_E0.step'),strict=True) if r['id'] not in new}
 assert len(src)==441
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




