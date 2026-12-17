from pathlib import Path
import csv,hashlib,re
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
def read(k):
 with (root/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
expected={'relief/datum':76,'relief/body':36,'relief/exit':24,'relief/edge':12,'relief/flanks':9,'spring/sizes':2,'spring/axial':432,'spring/fit':32,'spring/grid':24,'spring/oval':288,'spring/disc':24,'center/Gauge16':1,'center/bounds':81,'center/guide':216,'center/land':12,'center/path':36,'center/pitch':27,'center/release':11664,'center/transfer':54,'ref':16,'ref_initial':16,'geometry':192,'volume':84,'budget':8,'cal':80,'loaded':3024,'summary16':21,'fit16':2880,'fitSummary':10,'retention':20,'probe':432,'audit':18,'wall':96,'pin':36,'shock':60,'zones':4608,'threshold':12,'bore':144*18+288*12,'screen':30,'offset':592,'withdraw':6912,'verifyoffset':6}
for v in 'PTGS':
 expected['J16'+v+'_fitted']=40 if v=='S'else 36
 expected['jointPairs'+v]=130 if v=='S'else 86
 if v in 'PT':expected.update({'L16'+v+'_E0':505,'pairs16'+v:118,'scan'+v:3383})
for k,n in expected.items():
 r=read(k);assert len(r)==n,(k,n,len(r))
 if k.startswith(('J16','L16','center/Gauge')):
  assert len(set(t['id']for t in r))==n and (root/(k+'.step')).is_file()
  assert max(abs(float(t['delta']))for t in r)<1e-6
 if k.startswith(('pairs16','jointPairs')):assert max(abs(float(t['V']))for t in r)<1e-6
 if k.startswith('scan'):assert len(set(t['scene']for t in r))==11 and max(abs(float(t['common']or 0))for t in r)<1e-6
 if k in ('fit16','loaded','probe'):assert max(abs(float(t['res']))for t in r)<2e-6
for k,c,v in [('audit','eq',2e-6),('audit','law',1e-7),('wall','err',1e-6),('wall','energy',1e-8),('volume','err',1e-6),('shock','err',1e-6),('relief/datum','error',1e-6),('center/path','sweptOverlap',1e-6)]:
 assert max(abs(float(t[c]))for t in read(k))<v
for t in read('audit'):assert (root/t['file']).is_file()
for t in read('geometry'):
 assert (float(t['common'])>1e-6)==(t['test']in ['high','pin0.825'] or t['test']=='pin0.817' and t['item']=='monobloc')
for t in read('ref'):assert abs(float(t['V'])-float(t['W']))<1e-6
for t in read('fitSummary'):
 z=[r for r in read('fit16')if r['label']==t['label']and r['budget']==t['h']]
 assert len(z)==288 and sum(float(r['pin2'])<0 for r in z)==int(t['bad2'])
 for col,k,fn in [('minRet','ret',min),('maxInitial','initial',max),('lowPin','pin2',min)]:
  assert abs(fn(float(r[k])for r in z)-float(t[col]))<1e-7
assert abs(float(read('budget')[4]['m220'])+29.03947)<.0001
for e in (1,2):
 z=[t for t in read('withdraw')if int(t['e'])==e]
 assert len(z)==3456 and sum(float(r['pin'])<0 for r in z)==(0 if e==1 else 8)
 assert max(float(r['res']) for r in z)<2e-6
 rows=[t for t in read('verifyoffset')if int(t['e'])==e]
 assert all(float(t['law'])<1e-7 and float(t['eq'])<2e-6 and (root/t['file']).is_file() for t in rows)
 assert all((float(t['m'])<0)==(e==2)for t in rows)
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
print('PASS L16 archive checks')

