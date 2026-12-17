"""Proposed bench evidence form. Only report eligibility of individual readings, never release hardware."""
from pathlib import Path
import csv,sys,math
# one independent worst reading per metric and per station/specimen/state, raw trace separately
limits={
'thickness_mm':(.96,.98),'groove_d_mm':(8.54,8.60),'new_free_d_mm':(8.22,8.46),'edge_mm':(.60,None),
'interference_mm':(0,None),'entry_radial_um':(0,None),'pickup_um':(0,None),'axial_room_um':(0,None),
'tip_to_plate_um':(0,None),'clip_travel_um':(27,113),'key_min_um':(22,38),'key_max_um':(22,38),
'phase_abs_deg':(0,.1),'stop_deg':(0,1.02),'set_N':(2550,2690),'loss_um':(0,1),
'rest_N':(2000,3000),'loaded_N':(2000,3000),'shoulder_gap_um':(None,None),
'tooth_mark_um':(None,None),'clip_ejection':(None,None),'ring_set_um':(None,None),'peak_N':(None,None)}
strict={'interference_mm','entry_radial_um','pickup_um','axial_room_um','tip_to_plate_um'}
fields=['sample','station','state','metric','value','U','instrument','calibration','raw_path','operator','notes']
def verdict(metric,x,u):
 lo,hi=limits[metric]
 if x=='' or u=='':return 'MISSING'
 try:x,u=float(x),float(u)
 except ValueError:return 'INVALID'
 if not (math.isfinite(x) and math.isfinite(u) and u>0 and math.isfinite(x+u) and math.isfinite(x-u)):return 'INVALID'
 if lo is None and hi is None:return 'REVIEW'
 l=x-u;h=x+u
 if (lo!=None and h<lo) or (hi!=None and l>hi):return 'OUTSIDE'
 if lo!=None and (l<lo or (l==lo and metric in strict)) or hi!=None and h>hi:return 'UNCERTAIN'
 return 'IN_WINDOW'
if __name__=='__main__':
 if len(sys.argv)==1:
  with open('sample.csv','x',encoding='utf-8-sig',newline='')as f:
   w=csv.DictWriter(f,fields);w.writeheader()
   for k in limits:w.writerow(dict(metric=k))
  tests=[('set_N',2620,20,'IN_WINDOW'),('set_N',2560,15,'UNCERTAIN'),('set_N',2500,20,'OUTSIDE'),('stop_deg',1.0,.04,'UNCERTAIN'),('rest_N','','','MISSING'),('rest_N','nan',5,'INVALID'),('rest_N',2001,0,'INVALID'),('entry_radial_um',2,2,'UNCERTAIN'),('shoulder_gap_um',1,.3,'REVIEW')]
  for k,x,u,v in tests:
   y=verdict(k,x,u);print(k,x,u,y);assert v==y
 else:
  counts={};seen=set()
  with open(sys.argv[1],encoding='utf-8-sig',newline='')as f:
   for i,r in enumerate(csv.DictReader(f),2):
    k=r['metric'];y=verdict(k,r['value'],r['U'])
    if y=='IN_WINDOW' and any(not r[s].strip() for s in fields[:-1]):y='MISSING_METADATA'
    print(i,k,y);seen.add(k);counts[y]=counts.get(y,0)+1
  print('omitted',sorted(set(limits)-seen),'counts',counts,'NO RELEASE')
