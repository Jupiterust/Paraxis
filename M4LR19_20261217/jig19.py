from build18 import *
from audit17 import write
base=Path('E:/Paraxis/M4LR18_20261217')
def jig(a,spread,travel):
 # pins have diameter .90 and 8 free. Inboard end projects 0.8 inside stationary .97 nominal clip.
 x,y=ears(4.285)[1];x+=.85*spread
 z=a-travel
 left=g.block(-5,-2,z-19.805,10,162,3)
 for i in [-1,1]:
  blob=g.block(-5 if i<0 else 4, -2,z-17.0,1,162,4.195)
  left=g.union(left,blob)
 items={'holder':simple(left)}
 for i in [-1,1]:
  shoe=g.block(i*x-1,3,z-16.755,2,8,3.95)
  stem=g.cyl(.45,z-12.855,8.05,i*x,y)
  items['jaw'+str(i)]=simple(g.union(shoe,stem))
 return items
def wide(a,travel):
 # illustrative ring with ear centres moved apart by 1.7 mm. No strain solution.
 x,y=ears(4.285)[1];x+=.85;z=a-5.605-travel
 c=g.cyl(5.895,z,.97,0,-.25)
 c=g.cut(c,g.block(-2.18,0,z-.1,4.36,9,1.2))
 for i in [-1,1]:
  c=g.union(c,g.cyl(1.49,z,.97,i*x,y))
  c=g.cut(c,g.cyl(.6,z-.1,1.2,i*x,y))
 return simple(g.cut(c,g.cyl(4.545,z-.1,1.2)))
if __name__=='__main__':
 f=loadset(base/'J18C_fitted')
 k='LC';a,b=dims(k);T=axis(*k)
 import itertools
 rows=[]
 for label,spread,travel in [('feed',1,3),('lower',1,0),('seated',0,0)]:
  parts={i[3:]:g.tx(v[0],np.linalg.inv(T)) for i,v in f.items() if i.startswith(k+'_') and not i.endswith('_clip')}
  parts['clip']=wide(a,travel) if spread else ring(9,a-5.605,4.285,.97)
  items=jig(a,spread,travel)
  trial=export(label,{**parts,**items})
  for i,j in itertools.combinations(trial,2):
   if not any(p in items or p=='clip'for p in (i,j)):continue
   A=trial[i];B=trial[j]
   rows.append(dict(state=label,a=i,b=j,gap=g.dist(A,B),V=common6(A,B)))
  print(label,len(rows),max(t['V'] for t in rows),flush=True)
 write('jig',rows)
 tests=[]
 for theta in [0,1,1.5,2,5,15,90]:
  c=cos(radians(theta));s=sin(radians(theta));R=np.eye(4);R[:2,:2]=[[c,-s],[s,c]]
  u=g.tx(parts['clip'],R)
  t=items['jaw1']
  tests.append(dict(theta=theta,V=common6(u,t),gap=g.dist(u,t)))
 write('drift',tests)
