from makeL import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon,BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.gp import gp_Vec
from itertools import combinations
from pathlib import Path
import hashlib
def build():
 d={}
 def bx(k,x,y,z,a,b,c):
  d[k]=g.block(x-a/2,y-b/2,z,a,b,c)
 bx('BAT',0,0,110,60,168,52)
 bx('CPU',0,125,110,100,60,18)
 bx('PWR',0,-125,110,100,60,24)
 for j in (-1,1):bx('trunk'+str(j),59*j,0,104,10,318,12)
 for j in (-1,1):bx('runner'+str(j),21*j,0,104,10,318,6)
 for j in (-1,1):
  y=j*88
  bx('bar'+str(j),0,y,100,130,12,4)
  p=BRepBuilderAPI_MakePolygon()
  xy=[(orient(110)@np.array([83,y-6,t,1]))[:3]for t in [-10,10]]
  for x in [*xy,xy[1]*[1,1,0]+[0,0,100],xy[0]*[1,1,0]+[0,0,100]]:p.Add(g.gp_Pnt(*x))
  p.Close()
  d['shoe'+str(j)]=BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(),gp_Vec(0,12,0)).Shape()
 return d
def audit():
 d=build();save('bay',list(d.values()))
 table=[]
 for (k,q),z in zip(d.items(),get('bay.step'),strict=True):
  assert valid(z)[:2]==(1,True) and abs(vol(q)-vol(z))<1e-5
  table.append(dict(id=k,V=vol(z),**dict(zip('xyzXYZ',g.box(z)))))
 out10('bay.csv',table)
 own=[dict(a=i,b=j,d=g.dist(q,z),overlap=common6(q,z)) for (i,q),(j,z) in combinations(d.items(),2)]
 assert max(x['overlap'] for x in own)<1e-6
 out10('inside.csv',own)
 src=Path('E:/Paraxis/M4L_20261216')
 frame={r['id']:v for r,v in zip(readcsv(src/'frameB.csv'),get(src/'L01B_frame.step'),strict=True)}
 for b in [110,170]:
  for k in A:frame['joint'+str(b)+k]=box(b,58,mid(k)-6,-20,25,12,40)
 records=[]
 for k,x in frame.items():
  for n,q in d.items():
   # separate global axial bounds where possible
   z=g.box(x);r=g.box(q)
   sep=max(max(z[j]-r[j+3],r[j]-z[j+3]) for j in range(3))
   b=g.dist(q,x)if sep<1e-5 else sep
   records.append(dict(host=k,bay=n,d=b,kind='box' if sep>=1e-5 else 'dist',overlap=common6(x,q) if b<1e-5 else 0))
 print('touch',[r for r in records if r['d']<1e-5])
 assert max(r['overlap']for r in records)<1e-5
 out10('framecheck.csv',records)
 w=readcsv('bounds.csv');rows=[]
 for z in w:
  if z['scene']=='frameB':continue
  lo,hi=np.array([z[t] for t in 'xyzXYZ'],float).reshape(2,3)
  for row in table:
   r,s=np.array([row[t]for t in 'xyzXYZ']).reshape(2,3)
   for mode in ['fixed','up']:
    b=max(max(r-hi),max(lo-s)if mode=='fixed' else max((lo-s)[:2]))
    rows.append(dict(scene=z['scene'],host=z['part'],bay=row['id'],mode=mode,gap=b))
 for n in d:
  print(n,min((r for r in rows if r['bay']==n),key=lambda r:r['gap']))
 out10('motion.csv',rows)
 print('upper base minimum',min(r['gap']for r in rows if not r['bay'].startswith('shoe')))
 print('fixture volume',sum(x['V']for x in table[5:]))
 print('joint min',min((r for r in records if r['host'].startswith('joint')),key=lambda r:r['d']))
if __name__=='__main__':audit()
