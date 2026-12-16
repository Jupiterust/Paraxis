"""Read only, colocate joint motor.step or set PARAXIS_MOTOR. pip install cadquery-ocp-novtk==8.0.1.1.0 numpy"""
from pathlib import Path
import os,csv,hashlib
import geom as g
from itertools import combinations
p=Path(__file__).resolve().parent
motor=Path(os.environ.get('PARAXIS_MOTOR',str(p/'joint motor.step' if (p/'joint motor.step').is_file() else 'D:/下载/joint motor.step')))
assert g.file(motor)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
def parts(n):return list(g.walk(g.read(n),g.TopAbs_SOLID))
motorparts=parts(motor);assert len(motorparts)==4
def matrices():
 for z in csv.DictReader((p/'mount_T.csv').open(encoding='utf-8-sig')):
  if z['scene']=='E0' and z['side']=='L':
   yield (int(z['m']),z['typ']),g.np.array([[float(z['T%d%d'%(i,j)]) for j in range(4)] for i in range(3)])
def overlay(variant=False):
 ts=dict(matrices())
 s=parts(p/'K04.step');assert len(s)==88
 keys=[v['key'] for v in csv.DictReader((p/'K04_parts.csv').open(encoding='utf-8-sig'))]
 a=dict(zip(keys,s));ring=parts(p/'fixed/WireEnvelope.step')[0]
 for m in range(1,5):
  for i,v in enumerate(motorparts):a['M%d_%d'%(m,i)]=g.tx(v,ts[m,'fixed' if i else 'output'])
  a['W%d'%m]=g.tx(ring,ts[m,'fixed'])
 if variant:
  for k,v in zip(['BC2','BC3','BD2','BD3'],parts(p/'K04T_arms.step')):a[k]=v
  v=parts(p/'K04T_flange.step')[0]
  for m in range(1,5):a['M%d_0'%m]=g.tx(v,ts[m,'output'])
 return a
if __name__=='__main__':
 a=overlay(True);assert len(a)==108 and all(g.BRepCheck_Analyzer(x).IsValid() for x in a.values())
 boxes={k:g.box(v) for k,v in a.items()};data=[]
 for k,l in combinations(a,2):
  x,y=boxes[k],boxes[l]
  if max(max(x[h]-y[h+3],y[h]-x[h+3]) for h in range(3))>.01:continue
  b=g.BRepAlgoAPI_Common(a[k],a[l]);assert b.IsDone()
  v=sum(abs(g.mass(o)) for o in g.walk(b.Shape(),g.TopAbs_SOLID))
  data.append((k,l,v))
  if v>1e-6:print(k,l,v,flush=True)
 with (p/'overlay_pairs.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(['a','b','volume']);w.writerows(data)
 print('valid solids',len(a),'near',len(data),'max',max(v for _,_,v in data))
 assert max(v for _,_,v in data)<1e-6
