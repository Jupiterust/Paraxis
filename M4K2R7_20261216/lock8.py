from common8 import *
from math import pi
p=get('mount/P8C.step')
plate=get('mount/plate8B.step')[0]
poly=p[1];s=readmotor()[2]
# Backplate tabs act only on PA shell. axial overlap 1.88 mm.
rows=[];A=vol(plate);B=vol(poly)
for j in range(3):
 phi=math.radians(15+120*j);c=math.cos(phi);z=math.sin(phi)
 t=xf(np.array([[c,0,-z],[0,1,0],[z,0,c]]))
 u=g.tx(g.block(49.7,-32.1,-3,2.2,2,6),t)
 cut=g.tx(g.block(49.52,-32.2,-3.05,2.56,2.30,6.1),t)
 o=g.tx(g.block(49.7,-32.3,-3,2.2,.2,6),t)
 print(j,'inside',vol(u)-common6(u,s),vol(o)-common6(o,plate),'cut',common6(poly,cut),'expect',2.56*6.1*2.08,flush=True)
 plate=g.union(plate,u);poly=g.cut(poly,cut)
 rows.append(dict(j=j,angle=15+120*j,tab_volume=vol(u),outside=vol(u)-common6(u,s)))
assert valid(plate)[:2]==(1,True)and valid(poly)[:2]==(1,True)
print('net',vol(plate)-A,vol(poly)-B,'mass',.0027*(vol(plate)-A)+.0014*(vol(poly)-B))
print('overlaps',*[common6(plate,q)for q in [poly,p[0],*p[2:]]],flush=True)
savepart(plate,'plate8.step');savepart(poly,'shell8.step')
save8('tabs.csv',rows)
