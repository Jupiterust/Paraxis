from pathlib import Path
import csv,json,hashlib,math
import numpy as np
from math import pi,sin,cos,radians,asin
from numpy.linalg import norm
d=Path(__file__).parent
def rows(f):return list(csv.DictReader(f.open(encoding='utf-8-sig')))
def write(f,rr):
 with (d/f).open('w',encoding='utf-8-sig',newline='') as t:
  w=csv.DictWriter(t,list(rr[0]));w.writeheader();w.writerows(rr)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest().upper()
assert __debug__
for r in rows(d/'sources.csv'):assert sha(d.parent/r['path'])==r['sha256']
m=d.parent/'M0_M2_Engineering_20261214/M2_recovery/archived'
for line in (m/'SHA256.txt').read_text('utf8').splitlines():
 h,n=line.split('  ',1)
 if n in ['instances.csv','transforms.json','sources.csv']:assert sha(m/n)==h
geometry=json.loads((d/'geometry.json').read_bytes())
records=[];collisions=[];tally=[];info=[];meter={}
for code,folder in [('A','CAD_215320'),('B','CAD_215942')]:
 path=d/folder
 events=[json.loads(r) for r in (path/'events.jsonl').read_bytes().splitlines()]
 def op(k):return [r['data'] for r in events if r['op']==k]
 assert op('done')==[True] and op('exit')==[True] and not op('error')
 assert len(op('save'))==(16 if code=='A' else 7) and all(x['ok'] and not x['e'] for x in op('save'))
 assert len(op('readback'))==len(op('position'))==204
 assert len(op('regen'))==3 and all(x['status']==0 for x in op('regen'))
 assert len(op('reopen'))==3 and all(x['e']==0 for x in op('reopen'))
 assert all(x['er']==0 for x in op('host'))
 for row in (d/('copy.tsv' if code=='A' else 'variant.tsv')).read_text('utf8').splitlines():
  n,orig,h=row.split('\t')
  assert sha(path/n)==sha(d.parent/orig)==h
 meter[code]=dict(pid=op('new_process')[0],started=events[0]['time'],finished=events[-1]['time'],created=len(op('save'))-5,host_opens=len(op('host')),insertions=len(op('position')),reopen=len(op('reopen')),warnings=[x['w'] for x in op('reopen')],readback=len(op('readback')),leaf_groups=len(op('item')),mesh_files=len(list(path.glob('*.mesh.json'))),assy_mass=len(op('mass')),interference=len(op('hits')),assemblies=3,step=2)
 for j,key in enumerate(['F0_L','S1_R','F0_R']):
  stage=op('mass')[j]['stage'];assert stage.endswith(key+'.SLDASM')
  tr={v['name']:v for v in op('position')[68*j:68*j+68]}
  for q in (z for z in op('readback') if z['stage']==stage):
   v=tr[q['name']];assert q['fix'] and Path(q['file']).stem==v['id'] and max(abs(np.array(q['tr'])-v['real']))<1e-8
  items=[x for x in op('item') if x['stage']==stage];assert sum(x['n'] for x in items)==68
  assert abs(sum(x['n']*x['g'] for x in items)-op('mass')[j]['g'])<1e-5
  rr=[x for x in items if x['id'].startswith('D_')]
  assert len(rr)==11 and sum(x['n'] for x in rr)==46
  if not records:
   for x in rr:
    name=x['id'][2:];q=x['n']//2
    assert x['ov']==(name in ['Ball','Race','Tube','Bond'])
    if not x['ov']:assert abs(x['g']-x['mm3']*(.0027 if name in ['Base','Crank','Seat'] else .00785))<1e-8
    records.append(dict(id=name,per_chain=q,each_g=x['g'],volume_mm3=x['mm3'],line_g=x['g']*q,overridden=x['ov'],account='crank' if name=='Crank' else 'rod'))
  assert abs(sum(x['g']*x['n'] for x in rr)-2*sum(r['line_g'] for r in records))<1e-7
  hits=[x for x in op('overlap') if x['stage']==stage];assert len(hits)==op('hits')[j]['n']
  parts=0
  for h in hits:
   p,q=[tr[n] for n in h['pair']]
   num=sum(x['id'].startswith('D_') for x in (p,q));parts+=int(num>0)
   collisions.append(dict(code=code,stage=stage,kind=['host_host','new_host','new_new'][num],role_A=p['role'],role_B=q['role'],mm3=h['mm3']))
  tally.append(dict(code=code,stage=stage,total=len(hits),host_host=len(hits)-parts,new_related=parts))
  for f in path.glob('*'+key+'.STEP'):
   text=f.read_bytes();assert text.count(b'NEXT_ASSEMBLY_USAGE_OCCURRENCE')==68 and b'END-ISO-10303-21;' in text
write('BOM.csv',records);write('all_hits.csv',collisions);write('hits.csv',tally)
# Point strictly inside original pin and inside carbon wall, using projection of the pin centerline.
for k,g in geometry.items():
 if not k.startswith(('leaf','F0','S1')):continue
 c=g['channels'][1 if k.endswith('L') else 0];u,v,n=map(lambda key:np.array(c[key]),['U','V','n'])
 # C(t)=V-t*n, t along rod towards U. closest to pitch axis (x=z=0).
 z=np.array([1,0,1]);t=((v*z)@n)/((n*z)@n)
 center=v-t*n;normal=center*z/norm(center*z)
 sample=center-5.75*normal
 assert 13<t<302 and abs(normal@n)<1e-10 and norm(sample*z)<6 and abs(sample[1])<42
 e=c['Vrad']+(t+5.75)*2*sin(c['dn']/2)
 # For an actual orientation, rotate the chosen wall radius with the line, at same station.
 # test a point inside upstream seat in local coordinates on same wall
 axes=np.array([[.4750946218051469,0,-.8799347136758641],[0,1,0],[.8799347136758641,0,.47509462180514683]])
 candidates=[]
 for t2 in range(14,46):
  for w in (normal,-normal):
   pos=axes@(v-t2*n+5.75*w)
   delta=min(min(pos-[-32.5,-42,-7]),min([.5,42,7]-pos))
   candidates.append((delta-c['Vrad']-(t2+5.75)*2*sin(c['dn']/2),t2))
 seat,at=max(candidates)
 info.append(dict(key=k,t_mm=t,radial_mm=norm(sample*z),pin_y_mm=sample[1],nominal_wall_to_pin_depth_mm=6-norm(sample*z),pin_screen_mm=min(6-norm(sample*z),42-abs(sample[1]))-e,seat_screen_mm=seat,station_seat=at))
write('inside.csv',info)
mass=sum(r['line_g'] for r in records);crank=next(r['line_g'] for r in records if r['id']=='Crank')
reserve=json.loads((d.parent/'M4C_20261214/review.json').read_bytes())['reserve_g']
# Reserve not reduced for roots; keep full M4-C unallocated amount as a planning stress case.
loads=rows(d/'loads.csv')
assert len(loads)==192
part=lambda p:next(r['line_g'] for r in records if r['id']==p)
by={s:{h:max(float(x[h]) for x in loads if x['end']==s) for h in ['pin_abs_N','outer_abs_N','radial_hi_N','tilt_hi_deg','equiv_trial_N']} for s in 'UV'}
r=by['V']['radial_hi_N'];a=by['V']['pin_abs_N']
# Forces from distinct blocks used explicitly as a conservative rectangular screening combination.
gaps=dict(stack_nom=9.2-5-4,stack_min=9.17-5.03-4.02,stack_max=9.23-4.97-3.98,outer_min=1.52-.01+1.5-.01-(3+.03),outer_max=2.08+.01-(.5-.01)+1.5+.01-(3-.03))
summary=dict(metric='M4-D isolated design / offline',mass_all_g=mass,crank_g=crank,rod_g=mass-crank,reserve_stress_g=reserve,rod_plan_g=mass-crank+reserve,rod_left_g=30-(mass-crank+reserve),all_plan_g=mass+reserve,foot_after_actual_cranks_g=440+80+30+2*(mass+reserve),foot_with_full_crank_slots_g=440+80+30+40+2*(mass-crank+reserve),upper_ear_comparison_g=mass-crank+reserve+1.016547,limits=by,trial_gaps_mm=gaps,interference=tally,screen_pin=min(i['pin_screen_mm'] for i in info),screen_seat=min(i['seat_screen_mm'] for i in info),thrust_face_MPa=a/(pi*(2.6**2-2**2)),ear_axial_bend_MPa=6*a*10/(9.5*2**2),ear_transverse_bend_MPa=6*(r/2)*10/(2*9.5**2),base_moment_Nm=r*12/1000,drive_nominal_engagement_mm=2.6,drive_torque_interface_MPa=10000/(2*pi*3.5**2*2.6),adhesive_avg_MPa=765.8/(pi*10.7*16),adhesive_ends_mm3=part('Bond')/.0012,groove_wall_mm=8-6.35)
(d/'result.json').write_text(json.dumps(summary,indent=2))
(d/'cad_meter.json').write_text(json.dumps(meter,indent=2))
print(json.dumps(summary,indent=2))
