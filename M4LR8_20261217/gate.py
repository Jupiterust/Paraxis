from pathlib import Path
import hashlib,re,csv
if not __debug__:raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'L08P_E0':505,'assembly_pairs':518,'scanP':2961,'summary8':144,'summaryP':132,'eyesP':18304,'audit':276,'section8':368,'limit':2400,'sorted':216,'feedback':36,'cross':12,'budget':6,'kt8':8,'hub/J8':20,'hub/ring8':2496,'hub/assemblyP':116,'hub/touch8P':146,'frame/thermalP':80,'frame/loaded_fast':4992,'frame/retain':32,'frame/fit':64,'arm/eye':5}.items():
 assert len(read(k))==n,(k,len(read(k)))
r=read('L08P_E0')
assert len(set(t['id']for t in r))==505 and sum(int(t['replacement'])for t in r)==87
assert max(abs(float(t['delta']))for t in r)<1e-7
assert abs(636.8509261000813+sum(float(t['change_g'])for t in r)-float(read('budget')[4]['net']))<1e-6
for k in ('assembly_pairs','frame/contact','hub/touch8P'):assert max(abs(float(t['V']))for t in read(k))<1e-6
assert all(float(t['common']or 0)<1e-6 for t in read('scanP'))
assert sum(int(t['n'])for t in read('audit'))==4784
for k,tol in dict(tip=1e-9,work=1e-8,F=1e-5,balance=1e-6).items():assert max(float(t[k])for t in read('audit'))<tol
for k,n in dict(PN=0,PS=0,P7=96,P_smallSoft=44).items():assert sum(int(t['hit'])for t in read('summaryP')if t['tag']==k)==n
assert min(float(t['spare'])for t in read('sorted'))>.025
assert min(float(t['rad'])for t in read('frame/thermalP'))>.0085
assert max(float(t['balance'])for t in read('frame/loaded_fast'))<1e-8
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
print('PASS L08 archive checks')
