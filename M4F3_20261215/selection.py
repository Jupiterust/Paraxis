"""Analytical tolerance alternatives, not drawing tolerances. All gaps in micrometres."""
from pathlib import Path
import csv,math,itertools,json
d=Path(__file__).parent
rows=[]
for label,mid,rad,tol in [('F3',30,30,10),('F3R',22,24,10),('F3R_fit6',22,24,6),('F3R_pair',18,24,3),('F3R_pair2',20,26,4)]:
 for i,j in itertools.product([-40,0,40],repeat=2):
  h=1+i*24e-6;s=1+j*11.5e-6
  flat=9100*(h-s)+mid*h;arc=12000*(h-s)+rad*h
  lo=min(flat,arc)-tol
  a=4.55*s+(flat+tol)/2000
  reverse=2*(math.acos(4.55/6)-math.acos(a/(6*s)))
  rows.append(dict(model=label,al_K=i,steel_K=j,flat_min=flat-tol,circle_min=arc-tol,min_um=lo,angle_max_deg=math.degrees(reverse),arc_max_mm=24*reverse,margin_2um=lo-2))
with (d/'selection.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
for label in sorted(set(r['model'] for r in rows)):
 r=[q for q in rows if q['model']==label]
 print(label,min(q['min_um'] for q in r),max(q['angle_max_deg'] for q in r),max(q['arc_max_mm'] for q in r))
# At -40/+40 require >=2um, and at +40/-40 require <=0.5 degree, combined full dimension tolerance t.
H=.99904;S=1.00046;P=1.00096;T=.99954
a=math.radians(.5)/2
upper=2*T*(math.sqrt(36-4.55**2)*math.sin(a)+4.55*(math.cos(a)-1))*1000
print('critical tol',((upper-9100*(P-T))*H-(2+9100*(S-H))*P)/(P+H))

