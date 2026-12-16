from pathlib import Path
from math import cos,sin,radians,hypot,pi,degrees,copysign
from itertools import product
import csv
base=Path(__file__).resolve().parent
def read(f):
 with (base/f).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
a=read('results.csv');b=read('witness.csv')
assert len(a)==52 and len(b)==312
u={r['name']:r for r in a}
peak=0
for r in b:
 z=u[r['name']]
 ez=list(product([-.005,.005],repeat=3))[int(r['corner'])]
 x,y,t=map(float,[r['dx'],r['dz'],r['theta']]);k,g,c,gap=map(float,[z['K'],z['g'],z['C'],z['gap']])
 tx,ty=x-float(z['ex']),y-float(z['ez']);d=hypot(tx,ty);mul=c*max(0,d-gap)/d if d else 0
 fx=tx*mul;fy=ty*mul;M=0.
 assert max(abs(fx-float(r['Qx'])),abs(fy-float(r['Qz'])))<1e-6
 for i,p in enumerate([90,210,330]):
  ux,uy=sin(radians(p)),-cos(radians(p))
  for j,R in enumerate([16.5,18.3]):
   slip=x*ux+y*uy+R*t-ez[i]
   f=k/2*copysign(max(0,abs(slip)-g),slip)
   assert abs(f-float(r[f'f{1+2*i+j}']))<1e-6
   fx+=ux*f;fy+=uy*f;M+=f*R
 peak=max(peak,abs(fx-float(r['Fx'])),abs(fy-float(r['Fz'])),abs(M-float(r['My'])))
assert peak<2e-6
print('rows',len(a),len(b),'peak residual N or Nmm',peak)
for n,r in u.items():
 g=float(r['g']);s=0
 for e in product([-.005,.005],repeat=3):
  m=sum(e)/3
  x=sum(v*sin(radians(q))for v,q in zip(e,[90,210,330]))*2/3
  y=-sum(v*cos(radians(q))for v,q in zip(e,[90,210,330]))*2/3
  d=hypot(x-float(r['ex']),y-float(r['ez']))
  assert d<=float(r['gap']);s=max(s,d)
  for t in ((m-g)/19.2,(m+g)/19.2):
   for p,v in zip([90,210,330],e):
    assert all(abs(x*sin(radians(p))-y*cos(radians(p))+R*t-v)<=g+1e-9 for R in (15.6,19.2))
 print(n,'no load flat face span deg',degrees(2*g/19.2),'offset maximum mm',s)
