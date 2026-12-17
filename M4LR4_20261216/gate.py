from pathlib import Path
import hashlib, csv, re
p=Path(__file__).resolve().parent
def r(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha(f):return hashlib.sha256((p/f).read_bytes()).hexdigest().upper()
for table,n in [('readR_E0',529),('readR',138)]:
 rows=r(table)
 assert len(rows)==len({q['id']for q in rows})==n and all(q['valid']=='1' and abs(float(q['delta']))<.001 for q in rows)
for table,n in [('touch',576),('clear',218),('tray/touch',46)]:
 assert len(r(table))==n and all(float(a['hit'])==0 for a in r(table))
assert len(set(a['check'] for a in r('clear')))==64
for table,n in [('tray/lock',31),('tray/paths',338),('tray/sweep',32736),('fit',7352),('compare',21),('transfer',80),('budget',108),('motor/flexrear',9),('Rstation',16),('hole',12),('coupon',12),('section',360),('options',16)]:
 assert len(r(table))==n,table
assert min(float(i['sep'])for i in r('tray/paths'))>2.16
assert min(float(i['d'])for i in r('fit'))>.1999
assert all(float(i['err'])<1e-4 and float(i['bal'])<.001 for i in r('compare'))
for pre,path in [('L04','control/'),('L04R','')]:
 assert sha(path+'Rsol.npz')==next(q['sha256']for q in r('precision/'+pre+'_source') if q['file']=='Rsol.npz')
 assert len({(q['id'],q['side'])for q in r('precision/'+pre+'_cases')})==1664
m=sum(float(q['frame_g'])for q in r('readR'))-109.87528411650112+sum(float(q['g'])for q in r('tray/lock'))
assert abs(m-620.89384784)<1e-7
for k in ['REPORT.md','REPRO.md','precision/REPORT.md','tray/REPORT.md','motor/REPORT.md']:
 for target in re.findall(r'\]\(([^)]*)\)',(p/k).read_text(encoding='utf-8-sig')):
  v=((p/k).parent/target).resolve()
  if p in v.parents:assert v.exists(),target
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert sha(f)==h,f
 print(len(lines),'SHA256 match')
else:print('working copy - no release manifest yet')
print('PASS file and scope checks')

