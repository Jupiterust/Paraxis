from short12 import *
src=Path('E:/Paraxis/M4LR16_20261217')
def source(name):return {k:q for k,(q,x)in loadset(src/name).items()}
def slot(r,z,x,L,w):
 a=g.block(x,-w,z-r,L,2*w,2*r)
 for y in (-w,w):a=g.union(a,g.cyl(r,z,L,x,y,(1,0,0)))
 return simple(a)
def parts(key,f,version):
 T=axis(*key);a,b=dims(key);z=a-3.45
 def local(i):return g.tx(f[key+'_'+i],np.linalg.inv(T))
 if version=='S':
  cap=g.union(local('cap'),slot(1.26,z,7.25,.72,.20))
  cap=g.cut(g.cut(cap,slot(.84,z,-12,24,.20)),slot(.95,z,7.50,.9,.20))
  return {key+'_cap':g.tx(simple(cap),T)}
 sh=g.cut(local('monobloc'),g.block(-9,-9,a-6,18,18,3.7))
 sh=g.union(sh,g.ring(5.15,3.5,a-5.35,3.2))
 sh=g.cut(sh,g.ring(5.4,4.75,a-4.85,.85))
 washer=g.ring(6.4,5.18,a-3.95,.50)
 clip=g.cut(g.ring(6.3,4.78,a-4.85,.82),g.block(-1,0,a-5,2,7,1.3))
 thru=version=='B';hole=5.58 if thru else 5.17
 cap=g.union(g.ring(7.6,5.17,a-3.45,3.45),g.ring(10,5.17,a-1.2,1.2))
 cap=g.cut(cap,g.cyl(5.51,a-2.05,2.1))
 depth=3.6 if thru else 2.35
 cap=g.cut(cap,g.cyl(5.58,a-depth,depth-2.05))
 for sign in [-1,1]:
  def low(p,q):return p if sign==1 else -q
  cap=g.cut(cap,g.block(-12,low(6.6,12.6),a-3.55,24,6,1.85))
  sh=g.cut(sh,g.block(low(4.70,6),-.78,a-5.55,1.30,1.56,2.25))
  washer=g.union(washer,g.block(low(4.80,5.40),-.75,a-3.95,.60,1.5,.50))
  w=5.8 if thru else 5.55
  washer=g.union(washer,g.block(-.75,low(w,6.20),a-3.50,1.50,6.20-w,.60))
  u=5.68 if thru else 5.42
  cap=g.cut(cap,g.block(-.78,low(u,8),a-3.65,1.56,8-u,.85))
 return {key+'_'+k:g.tx(simple(q),T)for k,q in dict(monobloc=sh,cap=cap,washer=washer,clip=clip).items()}
def fit(f,mods,h):
 return {**{i:q for i,q in f.items()if h=='S' or not i.endswith(('_pull','_tab')) or i[:2]not in keys},**mods}
if __name__=='__main__':
 f=source('J16T_fitted')
 changes={}
 for h in 'SWB':
  mods={}
  for k in keys:mods.update(parts(k,f,h))
  changes[h]=mods
  trial=export('J17'+h+'_fitted',fit(f,mods,h))
  pairs('jointPairs'+h,trial,mods)
 full=source('L16T_E0')
 for h in 'SW':
  mods=changes[h]
  trial=export('L17'+h+'_E0',fit(full,mods,h))
  pairs('pairs17'+h,trial,mods)

