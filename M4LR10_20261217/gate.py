from pathlib import Path
import hashlib,re,csv
if not __debug__:raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'L10R_E0':509,'assembly_pairs':509,'scanR':3073,'summary10':114,'eyes10':15808,'audit':114,'section10':152,'window':4992,'feedback':54,'budget':10,'energy':2,'hub/J10':16,'hub/ring10':7904,'hub/assembly10':156,'hub/touch10':130,'frame/cycle':852,'frame/sample':8736,'frame/retain':64,'frame/step':2436,'frame/wing':285,'arm/stress10':76,'arm/patch':70,'hub/fix/J10K':4,'hub/path10':400,'hub/fix/pathK':400,'hub/fix/unhook':184,'warmAudit':48,'fineAudit':7,'escape':180,'escapePlus':232,'warmEvents':5980,'warmPath':1248,'warmTrial':14}.items():
 assert len(read(k))==n,(k,len(read(k)))
r=read('L10R_E0')
assert len(set(t['id']for t in r))==509 and sum(int(t['replacement'])for t in r)==82
assert all(abs(float(t['delta']))<(1e-4 if t['id']in ('LAC2','RAC2')else 1e-7)for t in r)
assert abs(624.5342806990952+sum(float(t['change_g'])for t in r)-float(read('budget')[8]['net']))<1e-6
for k in ('assembly_pairs','frame/contact','hub/touch10','hub/fix/unhook'):assert max(abs(float(t['V']))for t in read(k))<1e-6
assert all(float(t['common']or 0)<1e-6 for t in read('scanR'))
assert len(set(t['scene'] for t in read('scanR')))==11
assert sum(int(t['n'])for t in read('audit'))==1976
for k,tol in dict(tip=1e-9,work=1e-8,F=1e-5,balance=1e-6).items():assert max(float(t[k])for t in read('audit'))<tol
for k,n in dict(RN=0,RS=0,Rsmall=44,Rfit=0).items():assert sum(int(t['hit'])for t in read('summary10')if t['tag']==k)==n
assert .007<min(float(t['budget'])for t in read('window')if t['group']=='fit')<.0071
assert max(float(t['capError'])for t in read('warmAudit'))<1e-7
assert sum(int(t['count'])for t in read('warmAudit'))==253344
assert sum(int(t['segments'])for t in read('warmPath'))==7228
assert sum(r['path']!=r['sampled']for r in read('warmSequence'))==32
for f in ('hub/path10','hub/fix/pathK'):
 assert max(float(t['V'])for t in read(f)if t['mode']!='bad_center')<1e-6
 assert max(float(t['V'])for t in read(f)if t['mode']=='bad_center')>.011
assert max(float(t['V'])for t in read('escape')if t['stage']!='no_tilt')<1e-6
assert max(float(t['V'])for t in read('hub/fix/escapeK')if t['stage']=='tilt')>.078
assert 107.53<max(float(t['peak'])for t in read('fineAudit')if t['tag']=='RS')<107.54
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
print('PASS L10 archive checks')
