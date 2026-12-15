"""Signed rigid axial stack relative to housing, common end datum O. mm."""
from pathlib import Path
import csv,math,json
d=Path(__file__).parent
rows=[]
for r in csv.DictReader((d.parent/'temperature.csv').open(encoding='utf-8-sig')):
 if r['version']!='F3R' or int(r['signed_diameter_um']):continue
 al,st=int(r['al_K']),int(r['steel_K'])
 h=1+24e-6*al;s=1+11.5e-6*st
 # shaft position u (positive outward), hub back -6.6 h + v.
 # u >= both bottom and retainer limits. shaft shoulder to washer u <=9h-8.94s.
 # v>=u+6.6(h-s) and v<=2.2h-2.08s
 cap=33*h-33.1*s;bottom=10*s-10.22*h
 lo=max(cap,bottom);hi=9*h-8.94*s
 v0=lo+6.6*(h-s);v1=2.2*h-2.08*s
 # housing ID step at -6.8 h
 assert hi>lo and v1>=v0 and v0>-.2*h
 rows.append(dict(al=al,st=st,cap=cap,bottom=bottom,first='cap' if cap>bottom+1e-8 else 'bottom' if bottom>cap+1e-8 else 'tie',u_min=lo,u_max=hi,axial_play=hi-lo,hub_v_min=v0,hub_v_max=v1,hub_play=v1-v0,
   gap_step=.2*h+v0,cap_lead=cap-bottom,cap_lead_50um_error=cap-bottom-.05,
   gap_at_far_journal=9.06*h-9*s,cap_overlap=6.1*s-4.53*h,
   washer_overlap=6.6*s-6.012*h,
   rear_shoulder=6.8*s-6.012*h,hub_OD_approach=9.3*h-9*h))
with (d/'stack.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
for k in list(rows[0])[7:]:print(k,min(r[k] for r in rows),max(r[k] for r in rows))

