"""Independent cross-check via signed endpoint enumeration and support function."""
import math,json,csv,itertools,hashlib,numpy as np
from pathlib import Path
d=Path(__file__).resolve().parent
def rows(n):return list(csv.DictReader((d/n).open(encoding='utf-8-sig')))
def val(r,x):return float(r[x])
def save(n,data):
 with (d/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,data[0]);w.writeheader();w.writerows(data)
dr=rows('drive.csv');sr=rows('support.csv')
assert len(dr)==96 and len(sr)==384
web=[];Q={}
for path,sha in json.loads((d/'J_inputs.json').read_bytes()).items():
 b=(d.parent/path).read_bytes();assert hashlib.sha256(b).hexdigest().upper()==sha
 for side,leg in zip('LR',json.loads(b)['legs']):
  key=Path(path).name if 'leaf_' in path else Path(path).stem
  for j,o in enumerate(leg['support']['outputs'],1):
   k=key+'_'+side
   B=np.array(next(p.split('\t')[2:11] for p in (d/'R'/('r_F0_'+side+'.tsv')).read_text().splitlines() if p.split('\t')[1]==f'N{j}_case'),float).reshape(3,3)
   U,V=[np.array(list(itertools.product(*o[v])))@B.T for v in ['near_N','far_N']]
   for name,Z in [('near',U),('far',V)]:
    s=next(s for s in sr if s['model']=='F3R' and s['key']==k and int(s['ch'])==j and s['site']==name)
    assert np.max(abs(abs(Z).max(axis=0)-[val(s,t) for t in 'XYZ']))<1e-8
    assert max(np.hypot(Z[:,0],Z[:,1]))/54<=val(s,'journal_projected')+1e-9
   # Rectangular web 6 x b center at -12.65, normal stress at 4 corners.
   # F3/F3R difference captured; torsion reported separately.
   for v,w in [('F3',13),('F3R',11)]:
    for z in (0,9,15,27):
     normal=0;tor=0
     for u,t in itertools.product(U,V):
      P=u+t if z<=9 else t
      moments=np.cross([12.65,0,30-z],t)
      if z<=9:moments+=np.cross([12.65,0,12-z],u)
      tor=max(tor,abs(moments[2])/1000)
      normal=max(normal,abs(P[2])/(6*w)+abs(moments[0])/w**2+abs(moments[1])/(6*w))
     web.append(dict(key=k,ch=j,model=v,cut_mm=z,normal_MPa=normal,torsion_Nm=tor))
save('web.csv',web)
for v in ('F3','F3R'):
 for z in (0,9,15,27):
  q=[r for r in web if r['model']==v and r['cut_mm']==z]
  Q[v+'_'+str(z)]=[max(r[c] for r in q) for c in ('normal_MPa','torsion_Nm')]
tm=rows('temperature.csv');assert len(tm)==90
for r in tm:
 a=1+float(r['al_K'])*24e-6;s=1+float(r['steel_K'])*11.5e-6
 tol=float(r['signed_diameter_um'])/2000
 if r['centered_reverse_deg']:
  th=math.radians(val(r,'centered_reverse_deg'))/2
  x=math.sqrt(36-4.55**2)*s
  assert abs(4.55*s*math.cos(th)+x*math.sin(th)-((4.561 if r['version']=='F3R' else 4.565)*a+tol))<1e-10
  assert val(r,'circle_um')>=0
 else:assert min(val(r,'circle_um'),val(r,'flat_um'))<0
q=rows('stack.csv');assert len(q)==9
Q['axial']={k:[min(val(r,k) for r in q),max(val(r,k) for r in q)] for k in list(q[0])[7:]}
Q['candidate_relief']=[dict(recess_mm=x,adverse_chain_mm=y,worst_cap_lead_mm=min(val(r,'cap_lead')+x*(1+val(r,'al')*24e-6)-y for r in q)) for x in (0,.075,.12) for y in (0,.02,.05)]
for v in ['F3','F3R']:
 r0=[r for r in tm if r['version']==v]
 for tol in [0,6,10]:
  rr=[r for r in r0 if abs(val(r,'signed_diameter_um'))<=tol]
  Q[v+'_'+str(tol)+'um']=[min(val(r,'flat_um') for r in rr),min(val(r,'circle_um') for r in rr),max(val(r,'centered_reverse_deg') for r in rr if r['centered_reverse_deg']),sum(not r['centered_reverse_deg'] for r in rr)]
def get(p):return json.loads((d/p).read_bytes())
a=get('mass.json');a.update(get('R/mass.json'))
cost=[]
for v,m in a.items():
 for mass in (220,235,250):
  for has in [True,False]:
   z=2*(mass+m['crank']+m['rod']+(0 if has else m['shaft']))+110
   assert abs(z-m['group220' if has else 'group220_external']-2*(mass-220))<1e-8
   cost.append(dict(type=v,drive_g=mass,includes_shaft=has,g=z,heavy_g=z+2*(m['rod_high']-m['rod']),margin=650-z,bridge_unused_g=80-m['bridge_known']))
save('budget.csv',cost)
for tag,folder in [('F3','CAD_104850'),('F3R','R/CAD_105507')]:
 pairs=rows(folder+'/pairs.csv');assert len(pairs)==6077 and len(set(r['case'] for r in pairs))==38
 assert sum(get(folder+'/mesh_count.json').values())==38*79*39
 for pair in [('near','washer'),('far','retain')]:
  z=[r for r in pairs if r['A'].endswith('_'+pair[0]) and r['B'].endswith('_'+pair[1])]
  assert len(z)==76 and abs(min(val(r,'mesh_mm') for r in z)-(.09 if pair[0]=='near' else .1))<1e-5
 neg=[r for r in pairs if val(r,'screen_mm')<=0]
 assert len(neg)==62
 Q[tag+'_mesh_flags']={n:sum(r['B']==n for r in neg) for n in sorted(set(r['B'] for r in neg))}
(d/'checks.json').write_text(json.dumps(Q,indent=2))
print(list(Q.items())[:8],Q['candidate_relief'][-1],Q['F3R_10um'])

