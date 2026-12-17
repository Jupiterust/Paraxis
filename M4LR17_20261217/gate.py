from pathlib import Path
import csv,hashlib,re
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
def read(k):
 with (root/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
expected={'audit': 30, 'bias': 5760, 'biasCal': 36, 'budget': 6, 'cadCheck': 202, 'cases17': 5040, 'clip': 12, 'clock': 36, 'clockLimit': 44, 'clockPairs': 40, 'fitEnvelope': 36, 'forceEnvelope': 9, 'initial': 94, 'J17B_fitted': 36, 'J17S_fitted': 36, 'J17W_fitted': 36, 'jointPairsB': 90, 'jointPairsS': 30, 'jointPairsW': 90, 'L17S_E0': 505, 'L17W_E0': 505, 'lipEnvelope': 6, 'lock/backlash': 20, 'lock/catch': 30, 'lock/flanks': 20, 'lock/index': 8, 'lock/phase': 8, 'mass': 100, 'mesh17': 6, 'pairs17S': 38, 'pairs17W': 110, 'pin': 60, 'probe17': 144, 'scanS': 3383, 'scanW': 3402, 'summary': 12, 'tool/body': 14, 'tool/exit': 30, 'tool/flanks': 9, 'tool/motion': 15, 'tool/path': 361, 'tool/residual': 27, 'tool/roots': 6, 'tool/sections': 70, 'W37': 20, 'wall/matched': 12, 'wall/wall17': 102, 'zones': 3072}
expected['paired']=36
for k,n in expected.items():
 r=read(k);assert len(r)==n,(k,n,len(r))
 if k.startswith(('J17','L17','W37')):
  assert len(set(t['id']for t in r))==n and (root/(k+'.step')).read_bytes().rstrip().endswith(b'END-ISO-10303-21;')
  assert max(abs(float(t['delta']))for t in r)<1e-6
 if k.startswith(('jointPairs','pairs17','clockPairs')) or k=='clock':
  assert all(0<=float(t['V'])<=1e-6 for t in r)
 if k.startswith('scan'):
  assert len(set(t['scene']for t in r))==11 and sum(bool(t['common']) for t in r)==88
  assert all(0<=float(t['common'] or 0)<=1e-6 for t in r)
 if k in ('bias','cases17','probe17','mesh17'):assert max(abs(float(t['res'])) for t in r)<2e-6
 if k.startswith('wall/'):assert all(max(abs(float(t[v]))for v in ['forceErr','momentErr','energyErr'])<1e-8 for t in r)
for t in read('audit'):
 assert float(t['eq'])<2e-6 and float(t['law'])<1e-8 and (root/t['file']).is_file()
c=read('cadCheck')
for kind,v,hit in [('rotate',1.8,False),('rotate',1.9,True),('catch',.08,False),('catch',.14,True),('rigidEntry',0,True)]:
 a=[t for t in c if t['case']==kind and float(t['value'])==v and t['tag'] in 'SW' and t['j']!='tab']
 assert a and all((float(t['V'])>1e-6)==hit for t in a),(kind,v)
data=read('bias')+read('cases17')
for t in read('summary'):
 z=[float(r['ret'])for r in data if r['mode']==t['mode']]
 q=[float(r['P'])for r in data if r['mode']==t['mode']]
 assert min(q)==float(t['loadedMin']) and max(q)==float(t['loadedMax'])
 assert len(z)==int(t['n']) and min(z)==float(t['minP']) and max(z)==float(t['maxP'])
assert [float(t['minP'])>2000 for t in read('summary') if t['mode']in ['one','wide']]==[True,False]
assert abs(float(read('budget')[2]['vsT'])+3.31218941)<1e-6
print(len(expected),'tables checked')
for f in root.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://'in s:continue
  q=(f.parent/s).resolve()
  if root in q.parents:assert q.is_file(),s
if (root/'SHA256.txt').exists():
 rows=(root/'SHA256.txt').read_text().splitlines()
 for line in rows:
  h,k=line.split('  ',1);assert hashlib.sha256((root/k).read_bytes()).hexdigest().upper()==h,k
 print(len(rows),'SHA256 match')
print('PASS L17 archive checks')

