from pathlib import Path
import hashlib,re,csv
if not __debug__:raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'L07A_E0':505,'assembly_pairs':499,'scanA':1237,'scanB':1237,'summary7':102,'eyes7':14144,'slip':96,'audit':84,'energy':18,'strip':252,'edge':28,'travel':168,'qr':12,'retention':168,'budget':10,'hub/kt':8,'hub/load':3328,'hub/exact':96,'hub/J7':16,'arm/stress':72,'arm/metrics':12,'frame/thermal_now':120,'frame/wing':102,'frame/guide':31,'frame/retain':32,'frame/fit':96,'frame/effect':480}.items():
 assert len(read(k))==n,k
r=read('L07A_E0')
assert len(set(t['id']for t in r))==505 and sum(int(t['replacement'])for t in r)==83
assert max(abs(float(t['delta']))for t in r)<1e-6
assert abs(611.7931896282435+sum(float(t['change_g'])for t in r)-float(read('budget')[2]['net']))<1e-6
for k in ('assembly_pairs','frame/contact','hub/touch7'):assert max(abs(float(x['V']))for x in read(k))<1e-6
for k in ('scanA','scanB'):assert all(float(t['common'] or 0)<1e-6 for t in read(k))
ex=read('hub/exact')
assert max(float(t['common'])for t in ex)>26 and all(float(t['common'])<1e-6 for t in ex if float(t['theta'])==-50)
assert sum(int(t['n'])for t in read('audit'))==1456
for k,tol in dict(tip=1e-9,work=1e-8,F=1e-5,balance=1e-6).items():assert max(float(t[k])for t in read('audit'))<tol
for k,n in dict(original=96,both=96,mu02=0,mu05=0).items():assert sum(int(t['hit'])for t in read('summary7')if t['tag']==k)==n
assert min(float(t['cold'])for t in read('qr'))>.0085
assert max(abs(float(t['diff']))for t in read('qr'))<1e-10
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
print('PASS L07 archive checks')
