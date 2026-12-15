from pathlib import Path
import hashlib,json,math,csv,itertools
import numpy as np
from math import sqrt,asin,pi
d=Path(__file__).resolve().parent;s=d/'S';c=s/'CAD_110239'
def h(b):return hashlib.sha256(b).hexdigest()
def read(n):return list(csv.DictReader((d/n).open(encoding='utf-8-sig')))
def write(n,r):
 with (s/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
summary={}
models={'F2':(d.parent/'M4F_followup_20261215','CAD_102526'),'F3':(d,'CAD_104850'),'F3R':(d/'R','CAD_105507'),'F3S':(s,'CAD_110239')}
def flat(R,a):return 2*(a*sqrt(R**2-a**2)+R**2*asin(a/R))
assert __debug__
a={};mass=[];metrics=[]
for k,(r,folder) in models.items():
 data=[json.loads(x) for x in (r/folder/'events.jsonl').read_bytes().splitlines()]
 def ev(name):return [v['data'] for v in data if v['op']==name]
 assert ev('done')==ev('exit')==[True] and not ev('error') and not ev('overlap')
 assert [z['n'] for z in ev('hits')]==[0,0,0]
 assert all(v['status']==0 for v in ev('regen'))
 assert len(ev('save'))==25 and len(ev('reopen'))==3 and len(ev('part'))==20
 assert len(ev('position'))==len(ev('readback'))==3*(75 if k=='F2' else 79)
 assert all(x['fix'] and Path(x['file']).parent==(r/folder) for x in ev('readback'))
 for name in ['geometry.json','J_inputs.json','copy.tsv']:assert (r/name).read_bytes()==(s/name).read_bytes()
 metrics.append(dict(version=k,pid=ev('new_process')[0],start=data[0]['time'],end=data[-1]['time'],n_instances=len(ev('position')),n_assemblies=len(ev('assembly')),n_hits=sum(x['n'] for x in ev('hits')),warn=[v['w'] for v in ev('reopen')]))
 a[k]=json.loads((r/'mass.json').read_bytes())[k]
 m=a[k];m.setdefault('per_foot_hardware',ev('mass')[0]['g'])
 for motor,shaft in itertools.product([220,235,250],[True,False]):
  g=110+2*(motor+m['crank']+m['rod']+(0 if shaft else m['shaft']))
  assert abs(g- (m['group220'] if shaft else m['group220_external'])-2*(motor-220))<1e-7
  mass.append(dict(model=k,motor=motor,shaft_included=shaft,g=g,margin=650-g,high=g+2*(m['rod_high']-m['rod']),CAD_g=m['per_foot_hardware'],known_bridge=m['bridge_known'],drives_cap=(650-110)/2-m['crank']-m['rod']-(0 if shaft else m['shaft'])))
write('budget_all.csv',mass)
summary['metrics']=metrics
summary['mass']=a
assert abs((a['F3S']['crank']-a['F3R']['crank'])-((flat(6.012,4.561)-flat(6.012,4.559))*13.4*.0027+pi*(6.6**2-4.56**2)*.08*.00785))<1e-6
assert abs(a['F3R']['cases']-a['F3S']['cases']-2*pi*6.95**2*.12*.0027)<1e-6
assert abs(a['F3S']['per_foot_hardware']-a['F3R']['per_foot_hardware']-(a['F3S']['cases']-a['F3R']['cases'])-2*(a['F3S']['crank']-a['F3R']['crank']))<1e-6
cc=read('S/CAD_110239/pairs.csv');assert len(cc)==6077 and len(set(x['case'] for x in cc))==38
assert sum(json.loads((c/'mesh_count.json').read_bytes()).values())==38*79*39
summary['mesh']={}
for A,B,separation in [('near','washer',.04),('far','retain',.1),('case','U_fork',.2)]:
 p=[q for q in cc if q['A'].endswith('_'+A) and q['B'].endswith('_'+B)]
 assert len(p)==76 and abs(min(float(v['mesh_mm']) for v in p)-separation)<1e-5
 summary['mesh'][A]=min(p,key=lambda q:float(q['screen_mm']))
neg=[r for r in cc if float(r['screen_mm'])<=0]
summary['flags']={n:sum(r['B']==n for r in neg) for n in sorted(set(r['B'] for r in neg))}
assert set(summary['flags'])<=set('roll rcap rollb1 rollb-1 N1_washer N2_washer N1_retain N2_retain'.split())
# independent analytical check of projected shaft rectangle envelope
t=[];flat_radius=sqrt(36-4.55**2)
for v in read('selection.csv'):
 if v['model']!='F3R_pair':continue
 i,j=int(v['al_K']),int(v['steel_K'])
 for tol in [-3,0,3]:
  H=1+i*24e-6;S=1+j*11.5e-6
  gap=2*(4.559*H-4.55*S)+tol/1000;rad=2*(6.012*H-6*S)+tol/1000
  # solve analytically in tan(theta/2), smaller positive root
  g=gap/(2*S)
  u=g/(flat_radius+sqrt(flat_radius**2-g*(9.1+g)))
  angle=4*math.atan(u)
  assert abs((4.55*math.cos(angle/2)+flat_radius*math.sin(angle/2))*S-(4.559*H+tol/2000))<1e-10
  if tol==3:assert abs(math.degrees(angle)-float(v['angle_max_deg']))<1e-10
  if tol==-3:assert abs(min(gap,rad)*1000-float(v['min_um']))<1e-9
  t.append(dict(al_K=i,steel_K=j,tol_um=tol,flat_um=gap*1000,arc_um=rad*1000,angle_deg=math.degrees(angle),arc24=angle*24))
assert len(t)==27
write('thermal.csv',t)
summary['thermal']={'nominal':next(q for q in t if q['al_K']==q['steel_K']==q['tol_um']==0),'max':max(t,key=lambda q:q['angle_deg']),'min':min(t,key=lambda q:q['flat_um'])}
summary['stack']={k:min(float(x[k]) for x in read('S/stack.csv')) for k in ['cap_lead','cap_lead_50um_error','gap_step','axial_play','hub_play','cap_overlap','washer_overlap','rear_shoulder']}
(s/'verification.json').write_text(json.dumps(summary,indent=2))
print(summary['flags'],summary['thermal'],summary['stack'])


