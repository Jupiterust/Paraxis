from pathlib import Path
import json, math, csv
from math import pi,sqrt,asin,radians,cos,sin
from collections import Counter
base=Path(__file__).resolve().parent
p=base/'CAD_212334'
def read(f):
 rows=[json.loads(x) for x in f.read_bytes().splitlines()]
 return lambda op:[r['data'] for r in rows if r['op']==op]
a=read(p/'events.jsonl')
b=read(p/'inspect.jsonl')
old=read(base/'CAD_212040/events.jsonl')
assert __debug__ and a('exit')==b('exit')==old('exit')==[True] and not a('error') and not b('error')
assert [x['n'] for x in old('hits')]==[44,44] and len(old('overlap'))==88
assert [x['n'] for x in a('hits')]==[0,0] and not a('overlap')
assert all(r['ok'] and r['e']==0 for r in a('save')) and len(a('save'))==13
assert len(a('reopen'))==2 and all(r['e']==0 and r['w']==32 for r in a('reopen')+b('open'))
assert b('status')==[dict(rebuild=0,readonlyMode=True)]
L=315.706430880232
def seg(r,y):return y*sqrt(r*r-y*y)+r*r*asin(y/r)
def ball(r,h):return 2*pi*h*(r*r-h*h/3)
def ring(r,d,z):return pi*(r*r-d*d)*z
# Added web from x=6.5 to x=11.5, subtract circle overlap by integration
join=4*(45-seg(8,4.5)+2*6.5*4.5)
seat=ring(8,6,4)+ring(6,5.4,.5)+join+pi*36*1.5+ring(5.35,4.55,16)
qty=[1,2,2,2,2,4,4,2,4,2]
vol=[ring(6,5.5,L-26),seat,ball(4,2.5)-pi*4*5,pi*36*3-ball(4.02,1.5),pi*4*16-ring(2,1.7,1.2),ring(2.6,2,2.1),2*(9.5*7.5+pi*4.75**2/2-pi*4),ring(6,5.4,.5),(ring(3.4,1.725,1)-seg(3.4,1.45)+seg(1.725,1.45))*.5,ring(5.5,5.35,16)]
names='Tube Seat Ball Race Pin Collar Ear Keeper Clip Bond'.split()
rho=[None,2700,None,None,7850,7850,2700,2700,7850,1200]
mat=['30.3 g/m','6061-T6','GE4 proxy inner','GE4 proxy outer','1045 CD','steel proxy','6061-T6','6061-T6','steel proxy','1200 kg/m3 trial']
items={v['id'][5:]:v for v in b('item')}
assert len(items)==10 and sum(qty)==25
table=[]
for i,n in enumerate(names):
 r=items[n]
 g=vol[i]*rho[i]/1e6 if rho[i] else 30.3*(L-26)/1000 if i==0 else 3*vol[i]/(vol[2]+vol[3])
 assert abs(r['mm3']-vol[i])<1e-6 and r['n']==qty[i] and abs(r['g']-g)<1e-7,(n,r,vol[i],g)
 assert r['overridden']==(i in [0,2,3,9])
 table.append(dict(part=n,qty=qty[i],basis=mat[i],override=r['overridden'],cad_mm3=r['mm3'],formula_mm3=vol[i],cad_g=r['g'],formula_g=g,line_g=r['g']*qty[i]))
with (base/'BOM.csv').open('w',newline='',encoding='utf-8-sig') as out:
 w=csv.DictWriter(out,fieldnames=list(table[0]));w.writeheader();w.writerows(table)
mass=sum(r['line_g'] for r in table)
csum=sum(n*v for n,v in zip(qty,vol))
assert len(a('mass'))==2 and len(a('readback'))==50
for j,r in enumerate(a('mass')):
 assert r['n']==25 and abs(r['vol']-csum)<1e-6 and abs(r['g']-mass)<1e-8
 rows=[v for v in a('readback') if v['stage']==r['stage']]
 assert Counter(v['name'].split('-')[0][5:] for v in rows)==dict(zip(names,qty))
 positions={v['name']:v for v in a('position')[25*j:25*(j+1)]}
 for v in rows:
  t=v['tr'];elem=positions[v['name']]
  assert v['fix'] and max(abs(x-y) for x,y in zip(t,elem['real']))<1e-9
  assert v['file'].replace('\\','/').endswith('/CAD_212334/'+v['name'].split('-')[0]+'.SLDPRT')
  i=elem['i'];e=elem['end'];s=elem['s']
  phi=radians(j*16*e if i in (2,4,5,6,8) else 0)
  z=s*{5:3.55,6:5.6,8:7.15}.get(i,0)
  expected=[sin(phi),0,cos(phi),((0 if e==1 else L)+z*sin(phi))*.001,0,z*cos(phi)*.001]
  assert max(abs(m-n) for m,n in zip(t[6:12],expected))<1e-10 and abs(t[12]-1)<1e-10
step=(p/'C12R_Neutral.STEP').read_bytes()
assert step.count(b'MANIFOLD_SOLID_BREP')==10 and step.count(b'NEXT_ASSEMBLY_USAGE_OCCURRENCE')==25 and b'END-ISO-10303-21;' in step
consumed=sum(t['line_g'] for t in table[7:])
reserve=1.8-consumed
budget=mass+reserve
def load(F):
 return dict(N=F,pin_distributed_MPa=32*F*2.175/(pi*64),pin_center_MPa=32*F*2.8/(pi*64),shear_MPa=F/(8*pi),ear_bearing_MPa=F/16,ear_net_MPa=F/22,neck_MPa=F/36,adhesive_avg_MPa=F/(pi*10.7*16))
t=radians(16)
meta=dict(mass_g=mass,volume_mm3=csum,accessories_g=consumed,reserve_g=reserve,budget_g=budget,remaining_g=30-budget,delta_g=29.846513-budget,combo_plus5pct_tube_plus008_each_g=budget+.05*table[0]['line_g']+.16,tube_cap_g_m=30.3+1000*(30-budget)/(L-26),ear_ring_axial_gap_at16_mm=4.6-8*sin(t)-2*cos(t),collar_race_axial_gap_at16_mm=2.5*cos(t)-2.6*sin(t)-1.5,old_pin_distributed_770=32*770*2.5/(pi*64),old_pin_center_770=32*770*3.125/(pi*64),loads=[load(765.80),load(770)])
print(meta)
(base/'review.json').write_text(json.dumps(meta,indent=2))
