from pathlib import Path
import numpy as np,csv,collections,json,math,hashlib,zipfile
from math import pi
d=Path(__file__).parent
f=d.parent.parent/'M4F_followup_20261215'
def h(b):return hashlib.sha256(b).hexdigest().upper()
def out(n,rows):
 with (d/n).open('w',encoding='utf-8-sig',newline='') as p:
  a=csv.DictWriter(p,rows[0]);a.writeheader();a.writerows(rows)
stat={};bom=[];poses=[]
prior={r['id']:float(r['g']) for r in csv.DictReader((d.parent.parent/'M4E_20261214/BOM.csv').open(encoding='utf-8-sig'))}
for key,root,cad,prefix,N in [('F2',f,f/'CAD_102526','G_',75),('F3S',d,d/'CAD_110239','K_',79)]:
 assert (root/'make.cs').read_bytes()==(cad/'source.cs').read_bytes()
 op=collections.defaultdict(list)
 for r in map(json.loads,(cad/'events.jsonl').read_bytes().splitlines()):op[r['op']].append(r['data'])
 assert op['done']==op['exit']==[True] and not op['error']
 assert all(t['e']==t['w']==0 and t['ok'] for t in op['save'])
 assert all(t['e']==0 for t in op['reopen']) and all(t['status']==0 for t in op['regen'])
 assert len(op['assembly'])==len(op['hits'])==len(op['mass'])==3
 assert len(list(cad.glob('*.STEP')))==2 and len(op['save'])==25
 assert all(Path(x['file']).parent==cad for x in op['readback'])
 assert len(op['position'])==len(op['readback'])==3*N
 for line in (root/'copy.tsv').read_text().splitlines():
  n,p,x=line.split('\t');assert h((cad/n).read_bytes())==h((d.parent.parent/p).read_bytes())==x
 for file in cad.glob('*.STEP'):assert file.read_bytes().count(b'NEXT_ASSEMBLY_USAGE_OCCURRENCE')==N
 for j,pose in enumerate(op['assembly']):
  stage=op['hits'][j]['stage'];assert stage.endswith(pose+'.SLDASM')
  q={r['name']:r for r in op['readback'] if r['stage']==stage}
  pos=op['position'][j*N:(j+1)*N];layout=(root/('r_'+pose+'.tsv')).read_text().splitlines()
  assert len(pos)==len(layout)==len(q)==N
  err=0;rr={}
  for line,b in zip(layout,pos):
   tag,t,*m=line.split('\t');z=q[b['name']]
   assert z['fix'] and Path(z['file']).stem==b['id']==(prefix if tag.startswith('E_') else '')+tag and t==b['role']
   v=np.array(z['tr']);err=max(err,max(abs(v-np.array(m,float))));rr[t]=v[9:12]*1000
  assert err<1e-8
  for pref in ('N1_','N2_'):
   for x,y,r in [('U_Pin','V_Pin',315.706430880232),('U_Pin','shaft',24),('shaft','near',9),('shaft','far',27)]:
    assert abs(np.linalg.norm(rr[pref+x]-rr[pref+y])-r)<1e-6
  g={};qty=0
  for r in op['item']:
   if r['stage']!=stage:continue
   n=r['id'].removeprefix(prefix);qty+=r['n']
   if n.startswith('E_'):
    steel=n[2:] in 'pcap rcap pin shaft pitch roll lock retain washer bolt'.split()
    poly=n[2:] in ['flange','rollb']
    rho=1460 if poly else 7850 if steel else 2700
    if not poly:assert r['material']==('AISI 1045 Steel, cold drawn' if steel else '6061-T6 (SS)'),r
    assert bool(r['ov'])==poly and abs(r['mm3']*rho*1e-6-r['g'])<1e-6
   else:
    assert abs(prior[n]-r['g'])<1e-7
   g[n]=r['n']*r['g']
   if not j:bom.append(dict(version=key,id=r['id'],qty=r['n'],g=r['g'],subtotal=g[n],override=r['ov'],material=r.get('material','')))
  assert qty==N and abs(sum(g.values())-op['mass'][j]['g'])<1e-6
  poses.append(dict(version=key,pose=pose,N=qty,g=sum(g.values()),max_err=err,hits=op['hits'][j]['n']))
 def ear(l):return 4.4*(9.5*l+pi*4.75**2/2-pi*2**2)*.0027
 U,V=ear(9.2),ear(12)
 assert abs(g['E_footplate']-2*V-(73136.13327954877+8*pi*(1.65**2*5+3.1**2*3)-20*32*.4)*.0027)<1e-6
 if key=='F3S':
  A=2*(4.55*math.sqrt(36-4.55**2)+36*math.asin(4.55/6))
  shaftV=pi*(6.8**2*3.4+4.5**2*26.24-2.85**2*32.5-2.5**2*10.6)+A*13.46
  assert abs(g['E_retain']/2-(pi*(2.5**2*6+6.1**2*1.7)-6*1.3*.75)*.00785)<1e-6
  assert abs(g['E_washer']/2-2.08*pi*(6.6**2-4.56**2)*.00785)<1e-6
 else:shaftV=pi*(6.3**2*3.4+5.5**2*13.4+5.35**2*.95+4.5**2*25.25-(4.5**2-4.2**2)*.9-2.2**2*43)
 assert abs(g['E_shaft']/2-shaftV*.00785)<1e-6
 core=(sum(v for k,v in g.items() if k.startswith('D_'))+g['E_pin']+g['E_collar'])/2
 rod=core+U+V+1.204297;shaft=g['E_shaft']/2
 crank=sum(g.get('E_'+k,0) for k in ['crank','lock','retain','washer'])/2-U
 br=sum(g['E_'+k] for k in ['support','bridge_cross','bolt'])
 inc=2*(220+rod+crank)+110
 retain=sum(g['E_'+k] for k in ['roll','rcap','rollb','pitch','pcap','flange','portal','carrier'])
 rest=sum(g.values())-g['E_footplate']-retain-g['E_CPE']-g['AA2_main_tire']-g['AA2_hub']-g['E_case']-br
 assert abs(rest+2*(V+1.204297+220)+110-inc-2*shaft)<1e-6
 stat[key]=dict(per_foot_hardware=sum(g.values()),cases=g["E_case"],pid=op['new_process'][0],operations={k:len(v) for k,v in op.items()},U=U,V=V,core=core,rod=rod,rod_high=rod+.05*g['D_Tube']/2+2*.08,crank=crank,shaft=shaft,bridge_known=br,plate_with_posts=g['E_footplate']-2*V,retained=retain,group220=inc,group220_external=inc+2*shaft,group250=inc+60,inc_limit=220+(650-inc)/2,exc_limit=220+(650-inc)/2-shaft)
 print(key,stat[key])
 out('bom.csv',bom);out('poses.csv',poses)
 (d/'mass.json').write_text(json.dumps(stat,indent=2))

