import numpy as np,json,csv,hashlib,math,collections
from pathlib import Path
d=Path(__file__).resolve().parent
def write(n,rows):
 with (d/n).open('w',encoding='utf-8-sig',newline='') as f:
  o=csv.DictWriter(f,rows[0]);o.writeheader();o.writerows(rows)
allstat={};summary=[];bom=[]
for i,cad in enumerate([d/'CAD_223217',d/'CAD_223704']):
 assert (cad/'source.cs').read_bytes()==(d/('improved.cs' if i else 'make.cs')).read_bytes()
 rows=[json.loads(r) for r in (cad/'events.jsonl').read_bytes().splitlines()]
 ops=collections.defaultdict(list)
 for r in rows:ops[r['op']].append(r['data'])
 assert ops['exit']==[True] and ops['done']==[True] and not ops['error']
 count=81 if i else 77
 assert len(ops['readback'])==len(ops['position'])==count*3
 assert len(ops['reopen'])==len(ops['hits'])==len(ops['regen'])==3
 assert all(v['status']==0 for v in ops['regen'])
 assert all(v['ok'] and v['e']==v['w']==0 for v in ops['save'])
 assert all(v['e']==0 for v in ops['reopen'])
 mass={r['tag']:r['vol']*r['rho']*1e-6 for r in ops['part']}
 stat=allstat[cad.name]={k:len(v) for k,v in ops.items()}
 stat.update(pid=ops['new_process'][0],warnings=[v['w'] for v in ops['reopen']],start=rows[0]['time'],last=rows[-1]['time'])
 for f in cad.glob('*.STEP'):
  stat[f.name]=f.read_bytes().count(b'NEXT_ASSEMBLY_USAGE_OCCURRENCE')
 for r in (d/'copy.tsv').read_text().splitlines():
  a,p,h=r.split('\t');assert hashlib.sha256((cad/a).read_bytes()).hexdigest().upper()==h
 for j,pose in enumerate(ops['assembly']):
  stage=ops['hits'][j]['stage']; assert stage.endswith(pose+'.SLDASM')
  layout=(d/(('r_' if i else '')+pose+'.tsv')).read_text().splitlines()
  position=ops['position'][count*j:count*(j+1)]
  got={r['name']:r for r in ops['readback'] if r['stage']==stage}
  assert len(position)==len(got)==len(layout)==count
  delta=0;rr={}
  for r,p in zip(layout,position):
   part,role,*q=r.split('\t');z=got[p['name']];tr=np.array(z['tr'])
   assert z['fix'] and role==p['role'] and Path(z['file']).stem==p['id']==(('R_' if i and part.startswith('E_') else '')+part)
   delta=max(delta,np.max(abs(tr-np.array(q,float))))
   rr[role]=tr[9:12]*1000
  assert delta<1e-8
  for pref in ('N1_','N2_'):
   for x,y,r in [('U_fork','V_fork',315.706430880232),('U_fork','shaft',24),('shaft','near',9),('shaft','far',27)]:
    assert abs(np.linalg.norm(rr[pref+x]-rr[pref+y])-r)<1e-6
  hits=[r for r in ops['overlap'] if r['stage']==stage]
  assert len(hits)==ops['hits'][j]['n']
  g={}
  for r in ops['item']:
   if r['stage']!=stage:continue
   name=r['id'].removeprefix('R_')
   if name in mass:assert abs(mass[name]-r['g'])<1e-5,(name,r['g'],mass[name])
   g[name]=r['g']*r['n']
   if not j:bom.append(dict(variant=cad.name,id=r['id'],qty=r['n'],g=r['g'],subtotal_g=g[name],volume_mm3=r['mm3'],override=r['ov']))
  gm=ops['mass'][j]['g']
  assert abs(sum(g.values())-gm)<1e-4,(gm,sum(g.values()))
  summary.append(dict(variant=cad.name,stage=stage,N=count,mass_g=gm,readback_max=delta,overlaps=len(hits),pairs=str([h['pair'] for h in hits]),sum_mm3=sum(h['mm3'] for h in hits)))
 def tot(s):return sum(g.get('E_'+v,0) for v in s.split())
 ears=1.19097
 common=sum(v for k,v in g.items() if k.startswith('D_'))/2
 rod=common+g['E_base']/2+ears+1.204297
 drive=tot('shaft')/2
 crank=tot('crank lock washer retain')/2-ears
 bolts=tot('bolt')
 group=2*(220+crank+rod)+110+bolts
 other=tot('portal pitch flange carrier roll rollb')
 plate=g['E_footplate']
 # Full plate plus lightened plate to separate integrated posts via planar subtraction
 vp=180*100*8-8*math.pi*(1.65**2*5+3.1**2*3)
 if i:vp-=(6*40*47.5+6*97+2*44*(7.6+9))*6.6
 stat.update(rod_common=common,rod=rod,crank=crank,bolts=bolts,shaft=drive,group220=group,group220_ext=group+2*drive,drive_max_inclusive=220+(650-group)/2,other=other,plate=plate,plate_net=vp*.0027,feet_with_posts=other+plate-vp*.0027,plate_and_retained=plate+other,local_total=plate+other+group)
 print(cad.name,stat)
write('BOM.csv',bom);write('readback.csv',summary)
(d/'meter.json').write_text(json.dumps(allstat,indent=2))
print(summary[-3:])
