import hashlib,csv,json
from pathlib import Path
if not __debug__:raise RuntimeError
dir=Path(__file__).resolve().parent
def table(n):return list(csv.DictReader((dir/(n+'.csv')).open(encoding='utf-8-sig')))
def check():
 m=dir/'SHA256.txt'
 if m.exists():
  seen=set()
  for row in m.read_text().splitlines():
   h,n=row.split('  ',1)
   assert n not in seen and (dir/n).resolve().is_relative_to(dir)
   seen.add(n)
   assert hashlib.sha256((dir/n).read_bytes()).hexdigest().upper()==h,n
  print(len(seen),'hashes OK')
 b=table('configuration');x=table('delta')
 assert len(b)==len({r['id'] for r in b})==813 and len(x)==95
 assert sorted(int(r['index0']) for r in b if r['index0'])==list(range(801))
 assert x==[r for r in b if r['sha256']] and all(r['release']=='HOLD' for r in b)
 assert [sum(r['M17_state']==t for r in b) for t in ['estimated','included','unknown']]==[787,10,16]
 assert len(table('mass_pending'))==38 and all(not r['net_g']for r in table('mass_pending'))
 assert len(table('legacy'))==153 and sum(bool(r['alias'])for r in table('legacy'))==12
 refs=table('external')
 h={r['relative']:r['sha256']for r in refs}
 assert len(refs)==len(h)==572
 assert all(h[t['delta_source']]==t['sha256']for t in x)
 assert len(table('lr_sources'))==431
 for g in ['mech','drive','bench']:
  assert all(h[t['path']]==t['sha256'].lower()for t in table(g+'/sources'))
 a=table('control');v=table('axis_checks')
 assert len(a)==len(set(r['code'] for r in a))==110 and len(v)==1320
 assert set(json.loads((dir/'profiles.json').read_text()))==set(r['code']for r in a)
 assert all(int(r['over_track_ticks'])>0 for r in a)
 for p,n,axis in [('Pair',46,'RM3'),('U27',1,'LM4')]:
  g=[r for r in a if r['plan']==p];bad=[r for r in g if float(r['hip_margin_rpm'])<0]
  assert len(g)==55 and len(bad)==n and all(r['peak_axis']==axis for r in bad)
  group=[r for r in g if r['code'].startswith(p+'_main28')and r['code'][-2:] in [p[0]+str(i)for i in range(9)]]
  assert len(group)==9 and all(float(r['earlyRM3_uJ'])==0 and float(r['recovery'])>1 for r in group)
  for r in g:
   va=[d for d in v if r['code']==d['code']]
   assert len({d['axis']for d in va})==12
   assert max(float(d['peak_rpm'])for d in va if d['axis'][1]=='M')==float(r['hip_rpm'])
   for d in va:assert float(d['ratio'])==float(next(z for z in table('drive/axes') if z['axis']==d['axis'])[p+'_ratio'])
 assert len(table('package35'))==4 and all(t['measured']==t['release']==t['apply']=='0'for t in table('package35'))
 assert len(table('heat35'))==10
 tests=table('bench/tests');prev=set();src={t['id']for t in table('bench/sources')}
 assert len(tests)==18 and len(table('mech/parts'))==18
 for i,t in enumerate(tests,1):
  assert t['id']=='B%02d'%i and set(t['requires'].split())<=prev and set(t['sources'].split())<=src
  assert not any(t[k] for k in list(t)[10:]) and t['status']==('禁行'if i==18 else '待核，未执行')
  prev.add(t['id'])
 assert len(table('release'))==8 and all(t['status']=='HOLD'for t in table('release'))
 assert 'Joint29' in (dir/'REPORT.md').read_text(encoding='utf-8-sig')
 print('Proto01 PASS for archive consistency only. Joint29 paused. 0 physical tests. HOLD.')
if __name__=='__main__':check()

