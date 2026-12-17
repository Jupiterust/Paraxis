from itertools import product
from source14 import base as r13
import sys
sys.path.insert(0,str(r13/'frame'))
import retain13 as prior
from retain13 import *
def pair14():
 p,z=pair()
 for y in [.62,-4.62]:
  p=g.cut(p,g.block(-10,y,1.13,20,4,.2))
 return simple(p),z
prior.pair=pair14
parts={k:s for k,s in build().items() if k.startswith("key_")}
save("key14",list(parts.values()))
items=[];assert len(parts)==16
for (k,s),o,a in zip(parts.items(),get("key14.step"),[(i,v) for i,v in zip(readcsv(r13/'frame/retain.csv'),get(r13/'frame/retain.step'),strict=True) if i['id'].startswith('key_')],strict=True):
 assert k==a[0]['id'] and valid(o)[:2]==(1,True)
 V=precision(o)[0]; diff=V-precision(s)[0]
 outside=V-common6(o,a[1])
 items.append(dict(id=k,V=V,g=V*.00785,delta=(V-float(a[0]['V']))*.00785,err=diff,outside=outside))
 assert max(abs(diff),abs(outside))<1e-6
out10('key14.csv',items)
print(len(items),sum(r['g'] for r in items),sum(r['delta'] for r in items),max(abs(r['outside']) for r in items),flush=True)
p,z=pair14()
rows=[]
for row in readcsv(r13/"frame/stops.csv"):
 h,t,dy,stop=(float(row[i]) for i in ['z','t','offset','stop'])
 if t!=.88:continue
 for direction in [-1,1]:
  y=stop+direction*.005
  fork=g.tx(p,xf(np.eye(3),[0,-y,h-.29]))
  shoe=g.tx(z,xf(np.eye(3),[0,-dy,0]))
  hit=common6(fork,shoe)
  rows.append(dict(**row,y=y,hit=hit))
  assert (hit>1e-7)==(direction==1)
out10("stopTest.csv",rows)
rows=[]
for move,shift in product([0,.16,.43],[0,.03,.04]):
 for depth in [.01,.05]:
  top=.62-move if depth<.04 else np.sqrt(2.25**2-(1.935+shift)**2)
  rr=g.cyl(2.25,1.17-depth,.005,5.5-shift,move)
  cut=g.block(5.5-shift,move+top-.6,1.17-depth,3,.6,.005)
  core=g.BRepAlgoAPI_Common(rr,cut).Shape()
  area=common6(core,p)/.005
  s=np.linspace(top-.6,top,32769)
  calc=np.trapezoid(np.sqrt(2.25**2-s*s)-shift-1.935,s)
  rows.append(dict(move=move,shift=shift,top=top,depth=depth,measured=area,calc=calc,err=area-calc))
  assert abs(area-calc)<1e-6
out10('projection.csv',rows)
print('max projection',max(abs(r['err']) for r in rows))
