from pathlib import Path
import hashlib,re,csv
if not __debug__:raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'L09Q_E0':509,'assembly_pairs':365,'scanQ':3073,'summary9':102,'eyes9':14144,'audit':102,'section9':136,'window':7488,'feedback':102,'cross':34,'budget':10,'energy':3,'hub/J9':16,'hub/ring9':7072,'hub/assembly9':156,'hub/touch9':131,'frame/grid':392,'frame/wide_grid':196,'frame/retain':32,'frame/fit':64,'arm/stress9':85,'hub/J9H':4,'hub/pathH':375,'hub/rotH':42,'trayAudit':48,'fineAudit':7}.items():
 assert len(read(k))==n,(k,len(read(k)))
r=read('L09Q_E0')
assert len(set(t['id']for t in r))==509 and sum(int(t['replacement'])for t in r)==50
assert max(abs(float(t['delta']))for t in r)<1e-7
assert abs(623.6850451197905+sum(float(t['change_g'])for t in r)-float(read('budget')[6]['net']))<1e-6
for k in ('assembly_pairs','frame/contact','hub/touch9'):assert max(abs(float(t['V']))for t in read(k))<1e-6
assert all(float(t['common']or 0)<1e-6 for t in read('scanQ'))
assert len(set(t['scene'] for t in read('scanQ')))==11
assert sum(int(t['n'])for t in read('audit'))==1768
for k,tol in dict(tip=1e-9,work=1e-8,F=1e-5,balance=1e-6).items():assert max(float(t[k])for t in read('audit'))<tol
for k,n in dict(QN=0,QS=0,Qsmall=44,Qsort=0).items():assert sum(int(t['hit'])for t in read('summary9')if t['tag']==k)==n
assert .00698<min(float(t['budget'])for t in read('window')if t['group']=='fit')<.007
assert max(float(t['balance'])for t in read('trayAudit'))<1e-6
for k in ('frame/grid','frame/wide_grid','frame/challenge','frame/wide_challenge'):
 assert not any(int(r['fails']) for r in read(k))
assert sum(int(r['four']) for r in read('frame/wide_grid'))==20384
assert sum(int(r['D0'])for r in read('trayAudit') if int(r['temp'])==-60 and float(r['extra'])==0)==416
assert max(float(t['V'])for t in read('hub/pathH')if t['mode']!='bad_center')<1e-6
assert max(float(t['V'])for t in read('hub/pathH')if t['mode']=='bad_center')>.0039
assert 123.40<max(float(t['peak'])for t in read('fineAudit')if t['tag']=='QS')<123.41
for f in p.rglob('*.md'):
 for k in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  v=(f.parent/k).resolve()
  if p in v.parents:assert v.is_file(),k
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
print('PASS L09 archive checks')
