from pathlib import Path
from math import hypot,pi
import json,numpy as np,hashlib,csv
d=Path(__file__).parent;root=d.parent
man=json.loads((root/'F0F1_J_01/forces_sources.json').read_bytes())
# intersection of a 3.1-radius pocket with its neighbouring 5 mm squares by integration
from scipy.integrate import quad
holes=[(i*8.5,k*30+j*5.5) for i in (-1,1) for k in (-1,1) for j in (-1,1)]
areas=[]
for i in range(36):
 for j in range(20):
  x=-150+i*5;y=-50+j*5
  loss=0
  for a,b in holes:
   if not x-3.1<a<x+8.1 or not y-3.1<b<y+8.1:continue
   def dy(z):
    v=max(0,3.1**2-(z-a)**2)**.5
    return max(0,min(y+5,b+v)-max(y,b-v))
   loss+=quad(dy,max(x,a-3.1),min(x+5,a+3.1),epsabs=1e-8)[0]
  if loss>1e-8:areas.append((i*20+j,x,y,loss))
assert abs(sum(r[-1] for r in areas)-8*pi*3.1**2)<1e-5
print(len(areas),sum(r[-1] for r in areas))
force={}
for key,rec in man['keys'].items():
 p=rec['vector'];v=(root/p).read_bytes()
 assert hashlib.sha256(v).hexdigest()==man['inputs'][p]['sha256']
 a=json.loads(v)
 force[key]=np.array(a['contact']['grid'] if key=='F0' else a[rec['field']][:-1]).reshape(1440,3)
rows=[]
for k,f in force.items():
 for side in range(2):
  q=[]
  for i,x,y,l in areas:
   a,b,c=f[i+720*side]
   q.append(dict(key=k,side='LR'[side],index=i,x0=x,y0=y,lost_mm2=l,fx=a,fy=b,fz=c,nominal_N_limit_80kPa=.08*(25-l),excess_N=c-.08*(25-l)))
  rows.extend(q)
  print(k,side,sum(v['fz']>0 for v in q),sum(v['excess_N']>1e-8 for v in q),max(v['excess_N'] for v in q))
with (d/'contact_risk.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
