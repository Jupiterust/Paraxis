from pathlib import Path
import numpy as np,csv,math,json,hashlib
from math import sin,cos,pi
d=Path(__file__).parent
rows=lambda f:list(csv.DictReader(f.open(encoding='utf-8-sig')))
assert __debug__
me=json.loads((d/'result.json').read_text());g=json.loads((d/'geometry.json').read_bytes())
checks={}
for k,folder in enumerate(['CAD_215320','CAD_215942']):
 p=d/folder
 events=list(map(json.loads,(p/'events.jsonl').read_bytes().splitlines()))
 P={}
 for rec in events:
  a=rec['data']
  if rec['op']=='assembly':P[a]={};current=P[a]
  if rec['op']=='position':current[a['role']]=np.array(a['real'])
 for name,t in P.items():
  inp={v[1]:np.array(v[2:],float) for v in [x.split('\t') for x in (d/(name+'.tsv')).read_text().splitlines()]}
  assert set(inp)==set(t) and len(t)==68
  assert all(np.max(abs(inp[tag]-t[tag]))<1e-9 for tag in t)
  for j in ('N1_','N2_'):
   U,V,O=[t[j+s][9:12]*1000 for s in ['U_Pin','V_Pin','case']]
   O=O+16*t[j+'case'][6:9]
   assert abs(np.linalg.norm(V-U)-315.706430880232)<1e-5 and abs(np.linalg.norm(O-U)-24)<1e-5
   assert np.linalg.norm(U+24*t[j+'U_fork'][:3]-O)<1e-6
   assert np.linalg.norm(t[j+'Tube'][9:12]*1000+315.706430880232*t[j+'Tube'][:3]-V)<1e-6
   sole=t['footplate']
   assert abs((V+12*t[j+'V_fork'][:3]-1000*sole[9:12])@sole[6:9]+42)<1e-6
 for name in ('Pitch_axis','CPE_seat'):
  a=[v for v in rows(p/'focus.csv') if v['A']==name]
  assert len(a)==380 and sum(float(v['mesh_mm'])==0 for v in a)==(114 if k==0 else 0)
  checks[str(k)+'_'+name]=min(float(v['screen_mm']) for v in a)
 b=json.loads((p/'mesh_count.json').read_bytes())
 assert sum(b.values())==38*2278
 assert len(rows(p/'mesh_review.csv'))==(241 if k==0 else 13)
 # Shaft and case via native tessellation z limits.
 for n,expected in [('L_N1_shaft',13),('L_N1_case_archive',16),('AA2_pitch_pin' if k==0 else 'B_short_pitch',84 if k==0 else 72)]:
  V=np.array(json.loads((p/(n+'.mesh.json')).read_bytes())).reshape(-1,3)
  assert abs(np.ptp(V[:,2])-expected)<1e-4,n
 # Physical envelope actual sample and exact stack at ends
assert min(float(r['pin_screen_mm']) for r in rows(d/'inside.csv'))>0
assert min(float(r['seat_screen_mm']) for r in rows(d/'inside.csv'))>0
# off-axis pin capability from per-row forces independently projected
peak=[]
for a in rows(d/'loads.csv'):
 k=a['key'];j=int(a['channel'])-1;i='LR'.index(a['side']);z=g[k+'_'+a['side']]
 leg=json.loads((d.parent/'F0F1_J_01/result'/(k if k.endswith('.json') else k+'.json')).read_bytes())['legs'][i]['support']['outputs'][j]
 r,p=z['r'],z['p']
 f=np.mean(leg['rod_force_on_rod_'+a['end']+'_N'],axis=1)
 axis=np.array([0,1,0]) if a['end']=='U' else np.array([sin(r)*sin(p),cos(r),-sin(r)*cos(p)])
 axial=f@axis*((-1)**(i+j));rad=math.sqrt(f@f-axial**2)
 assert float(a['pin_axial_lo'])<=axial<=float(a['pin_axial_hi']) and rad<=float(a['radial_hi_N'])
 assert abs(f@z['channels'][j]['bore'])<=float(a['outer_abs_N'])
 peak.append(abs(axial))
checks.update(peak_mid_N=max(peak),upper_ear_transfer_g=2*.5082734961483337)
# D upper fork material over same two 2 mm lips as old pair plus added length 1.7, including overlap to x9.2 once
checks['new_ear_partition_g']=checks['upper_ear_transfer_g']+2*1.7*2*9.5*.0027
checks['rod_charged_same_ears_g']=me['rod_plan_g']+checks['upper_ear_transfer_g']
checks['rod_charged_extended_ears_g']=me['rod_plan_g']+checks['new_ear_partition_g']
checks['residual_extended_g']=30-checks['rod_charged_extended_ears_g']
checks['tube_plus5_bearing_plus008_g']=checks['rod_charged_extended_ears_g']+.05*8.77810485567104+.16
# lower ring axial tolerance relative to seated shoulder; widths and locations independent trial
checks['outer_locked_float_lo']=2.08-.01-(.5+.01)+1.5-.01-(3+.03)
checks['outer_locked_float_hi']=2.08+.01-(.5-.01)+1.5+.01-(3-.03)
checks['outer_insertion_clearance_min']=1.52-.01+1.5-.01-(3+.03)
checks['groove_min_span']=2.08-.01-1.52-.01
checks['groove_ring_play_min']=checks['groove_min_span']-.51
checks['tube_limit_g_m']=30.3+checks['residual_extended_g']/.28970643088
checks['axial_migration_mm']=.28/2
checks['combined_fixed_other_delta_g']=checks['residual_extended_g']-.16
print(checks)
(d/'independent.json').write_text(json.dumps(checks,indent=2))
