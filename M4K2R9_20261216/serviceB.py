from merge10 import *
from math import pi,cos,sin
a=local6()
b=a['F1_0']
r=b
ss=get('service10.step')
assert len(ss)==15 and all(valid(v)[:2]==(1,True) for v in ss)
print('bounds',g.box(r))
l=[]
for j in range(6):
 phi=j*pi/3;pos=[53*cos(phi),0,53*sin(phi)]
 v=vol(r);r=g.cut(r,bolt(1.8,pos,-43,-39))
 assert valid(r)[:2]==(1,True)
 l.append(dict(j=j,removed=v-vol(r)))
q=savepart(r,'servicePlate.step')[0]
for j in range(6):
 phi=j*pi/3;pos=[53*cos(phi),0,53*sin(phi)]
 gauge=bolt(1.6,pos,-65,-39.5)
 l[j].update(clear=g.dist(gauge,q),overlap=common6(gauge,q),nearHead=min(g.dist(gauge,a['F1_'+str(h)]) for h in range(1,7)))
print('old new mass',vol(b)*.0027,vol(q)*.0027)
print(l,flush=True)
print('mass',sum(vol(v)*(.0027 if j in (0,14) else .0014 if j==1 else .00785)for j,v in enumerate(ss)))
out10('servicePlate.csv',l)
savepart(g.compound([*ss,q,*[a['F1_'+str(h)]for h in range(1,7)]]),'serviceB.step')
