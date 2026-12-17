from pathlib import Path
import hashlib, csv, re
p=Path(__file__).resolve().parent
def r(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
for table,n in [('readI_E0',521),('readS_E0',533),('readS',150),('readT',150),('readI',138)]:
 rows=r(table)
 assert len(rows)==len({q['id']for q in rows})==n and all(q['valid']=='1' and abs(float(q['delta']))<.001 for q in rows)
for key in 'IST':
 a=r('mass'+key);assert len(a)==(138 if key=='I' else 150)
 m=sum(float(i['V'])*(.00785 if i['key'].startswith(('clip','pin','washer'))else .0027)for i in a)
 assert abs(m-sum(float(i['g']) for i in a))<1e-7
 print(key,'frame',m,'net',m-109.8752841165)
 assert len(r(key+'station'))==16
assert len(r('compare'))==72 and len(r('budget'))==108 and len(r('transfer'))==590
assert all(float(i['err'])<1e-4 and float(i['bal'])<.001 for i in r('compare'))
assert len(r('clip_centers'))==32 and len(r('tray/split'))==23
assert min(float(i['sep'])for i in r('tray/paths'))>4.30
for tag,n in [('',570),('I',486)]:
 assert len(r(tag+'touch'))==n and all(float(i['hit'])==0 for i in r(tag+'touch')+r(tag+'clear'))
 assert len({q['check']for q in r(tag+'clear')})==96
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
