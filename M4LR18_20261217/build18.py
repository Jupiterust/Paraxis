from short12 import *
from math import sin,cos,radians
src=Path("E:/Paraxis/M4LR17_20261217")
def source(name):return {k:q for k,(q,x)in loadset(src/name).items()}
def spec(tag):
 dc=tag=='D'; d=10 if dc else 9; z=.35 if tag=='C' else 0
 return d,4.19+z,5.29+z,6.09+z,4.35 if dc else 4.55
def ears(R):
 return [(s*(R+1.65)*sin(radians(19)),(R+1.65)*cos(radians(19)))for s in [-1,1]]
def ring(d,a,R,thick=1):
 # assumed profile with max section opposite gap, not production data
 width=1.7 if d==9 else 1.8
 q=g.cyl(R+width-.31,a,thick,0,-.31)
 q=g.cut(q,g.block(-1.33,0,a-1,2.66,12,thick+2))
 for x,y in ears(R):
  q=g.union(q,g.cyl(1.55,a,thick,x,y))
  q=g.cut(q,g.cyl(.6 if d==9 else .75,a-1,thick+2,x,y))
 q=g.cut(q,g.cyl(R,a-1,thick+2))
 return simple(q)
def parts(k,f,h):
 T=axis(*k);a,b=dims(k);d,l,r,end,base=spec(h);R=(d-.43)/2
 def local(i):return g.tx(f[k+'_'+i],np.linalg.inv(T))
 sh=g.cut(local('monobloc'),g.block(-9,-9,a-8,18,18,5.7))
 sh=g.union(sh,g.ring(5.15,3.50,a-4.19,1.99))
 sh=g.union(sh,g.ring(d/2,3.50,a-end,end-4.19+.10))
 sh=g.cut(sh,g.ring(5.4,R,a-r,r-l))
 cap=g.union(g.ring(7.6,5.17,a-3.45,3.45),g.ring(10,5.17,a-1.2,1.2))
 cap=g.cut(cap,g.cyl(5.51,a-2.05,2.1))
 cap=g.cut(cap,g.cyl(5.58,a-2.45,.40))
 washer=g.ring(6.4,5.18,a-4.25,.80)
 for sign in [-1,1]:
  def low(p,q):return p if sign==1 else -q
  cap=g.cut(cap,g.block(-12,low(6.6,12.6),a-3.55,24,6,1.85))
  sh=g.cut(sh,g.block(low(base,6),-.78,a-7,6-base,1.56,3.70))
  washer=g.union(washer,g.block(low(base+.1,5.40),-.75,a-4.25,5.30-base,1.5,.8))
  washer=g.union(washer,g.block(-.75,low(5.55,6.20),a-3.50,1.5,.65,.6))
  cap=g.cut(cap,g.block(-.78,low(5.42,8),a-3.65,1.56,2.58,.85))
 if h=='C':washer=g.union(washer,g.ring(6.4,4.60,a-4.60,.35))
 clip=ring(d,a-r,R)
 return {k+'_'+i:g.tx(simple(q),T)for i,q in dict(monobloc=sh,cap=cap,washer=washer,clip=clip).items()}
if __name__=='__main__':
 f=source('J17W_fitted');full=source('L17W_E0')
 for h in 'CND':
  mods={}
  for k in keys:mods.update(parts(k,f,h))
  trial=export('J18'+h+'_fitted',{**f,**mods})
  pairs('jointPairs'+h,trial,mods)
  if h!='D':
   trial=export('L18'+h+'_E0',{**full,**mods})
   pairs('pairs18'+h,trial,mods)
