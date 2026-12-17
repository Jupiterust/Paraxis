from short12 import *
import math
D=d.parent/'M4LR15_20261217'
f=loadset(D/'J15D35_fitted')
rows=[]
for key in keys:
 a,b=dims(key)
 sh=g.tx(f[key+'_monobloc'][0],np.linalg.inv(axis(*key)))
 for t0,t1 in [(4.50,4.90),(4.45,5.35),(2.36,2.54)]:
  # Solid shaft material in the contact annulus at intact sections and absence outside nominal radius
  inner=common6(sh,g.ring(5.15,3.5,a-t1,t1-t0))
  ref=math.pi*(5.15**2-3.5**2)*(t1-t0)
  outer=common6(sh,g.ring(5.35,5.15,a-t1,t1-t0))
  assert abs(inner-ref)<1e-6 and abs(outer)<1e-6
  rows.append(dict(key=key,t0=t0,t1=t1,expected=ref,intersection=inner,excess=outer))
out10('land.csv',rows)
print(len(rows),max(abs(t['intersection']-t['expected'])for t in rows))
