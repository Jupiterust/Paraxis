from lock4 import *
sys.path.insert(0,str(p.parent/'arms'))
from arm4 import mk4
from design import mkSlave,valid
for j in 'CD':
 for i in (2,3):
  pin=kit4(j)['pin']
  x=min(pair(j))
  for n,v in [('B',mk4(j,i)),('A',mkSlave(j,i))]:
   for t,w in [('pin',pin),('tail_die',ax(x+31.4,x+47,7.2)),('head_die',ax(x-15,x-5,6.7)),('insert',ax(x-45,x-3.35,6.8)),('blank',ax(x+29.75,x+33.6,5))]:
    r=g.BRepAlgoAPI_Common(v,w)
    print(j,i,n,t,g.dist(v,w),g.mass(r.Shape()),flush=True)

