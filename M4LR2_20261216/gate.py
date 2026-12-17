from pathlib import Path
import hashlib, csv, re
p=Path(__file__).resolve().parent
def r(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
for table,n in [('readM_E0',509),('readM',138),('readC_E0',509),('readC',106),('readH',106)]:
 rows=r(table)
 assert len(rows)==len({q['id']for q in rows})==n and all(q['valid']=='1' and abs(float(q['delta']))<.001 for q in rows)
for key in 'MHC':
 a=r('mass'+key+'W');assert len(a)==138
 m=sum(float(i['V'])*(.00785 if i['key'].startswith(('clip','pin','washer'))else .0027)for i in a)
 assert abs(m-sum(float(i['g']) for i in a))<1e-7
 print(key,'frame',m,'net',m-109.8752841165)
 assert len(r(key+'station'))==16
assert len(r('compare'))==54 and len(r('refined'))==3
assert all(float(i['err'])<1e-4 and float(i['bal'])<.001 for i in r('compare')+r('refined'))
assert len(r('joints/rows'))==13312
assert len(r('slide'))==720 and len(r('bay/exact'))==11616
assert len(r('touch'))==458 and all(float(i['hit'])==0 for i in r('touch')+r('clear'))
assert len({q['check']for q in r('clear')})==64
assert min(float(i['d']) for i in r('fit'))>.1999 and len(r('fit'))==7352
for k in ['REPORT.md','REPRO.md']:
 for target in re.findall(r'\]\(([^)]*)\)',(p/k).read_text(encoding='utf-8-sig')):
  if not target.startswith('../'):assert (p/target).exists(),target
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
else:print('working copy - no release manifest yet')
print('PASS file and scope checks')
