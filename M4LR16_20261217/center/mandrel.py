from short12 import *
D=d.parent/'M4LR15_20261217'
f=loadset(D/'J15D35_fitted')
rows=[]
def gauge(stop):
 v=g.cyl(3.49,-stop,stop-.10)
 return simple(g.cut(v,g.block(-4,-1.05,-4.8,8,2.1,5)))
# centered in local coordinates, t=-z
tool=export('Gauge16',{'fork_gauge':gauge(9.0)})['fork_gauge']
sweep=gauge(14.5)
for k in keys:
 a,b=dims(k)
 T=axis(*k)
 def local(i):return g.tx(f[k+'_'+i][0],np.linalg.inv(T))
 H=np.eye(4);H[2,3]=a
 v=g.tx(sweep,H);u=g.tx(tool,H)
 for tc in (3.4,3.45,3.55):
  pin=g.cyl(.8,a-tc,20,-10,0,(1,0,0))
  plain=g.cyl(3.49,a-9,8.9)
  j=common6(pin,plain)
  assert j>10
  for part,q in [('sh',local('monobloc')),('cap',local('cap')),('pin',pin)]:
   # only original sh/cap to bound tool path in the current ID, tc shifts modeled only on the separate pin
   V=common6(q,v)
   assert abs(V)<1e-6
   rows.append(dict(k=k,tc=tc,part=part,solidPinOverlap=j,sweptOverlap=V,dist=g.dist(v,q)))
out10('path.csv',rows)
print(rows[:3])
