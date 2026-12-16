from pathlib import Path
import csv,math,re,hashlib
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def peak(r,k):return max(abs(float(x[k])) for x in r)
def eq(x,y):assert abs(x-y)<.0051,(x,y)
for k,n,w in [('Apairs',749,'volume'),('corepairs',195,'v'),('adapter',4,'overlap'),('tabs',3,'outside')]:assert peak(get(k,n),w)<1e-6
v=get('Avolume',176);assert len(set(q['k']for q in v))==176 and peak(v,'delta')<1e-6
w=get('K08C_fit',26576);assert min(float(x['d'])for x in w)>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
assert '66 renders OK' in (base/'render.log').read_text()
assert sum(line.startswith('withdraw ') and line.endswith(' 0 0') for line in (base/'clear.log').read_text().splitlines())==14
print('K08C geometry records OK')
for k,n in [('pilot',9856),('key/cases',116),('key/witness',696),('pin/pin',40),('seat_witness',1440),('web',8280),('pin/detail',72),('before',822),('after',822)]:get(k,n)
r=get('pin/offsets',36);assert sum(int(x['n'])for x in r)==118800 and peak(r,'maxErr')<1e-6
v=get('nine',144);eq(peak([q for q in v if float(q['kt'])==1e6 and q['gap']=='40' and q['group']=='challenge'],'P'),1422.078)
v=get('seat_stiffness',21120)
assert len({tuple(x[k]for k in ['tag','K','i','m','f'])for x in v})==21120
for x in v:assert abs(abs(float(x['axial']))+float(x['moment'])/1.7396-float(x['lift']))<1e-7
for q in get('seat_summary',60):
 s=[x for x in v if all(x[k]==q[k]for k in ['tag','K','group'])]
 assert len(s)=={'foot':768,'challenge':576,'450':32,'Q1':32}[q['group']]
 for k in list(q)[3:]:assert abs(peak(s,k)-float(q[k]))<1e-7
 if q['tag']=='single' and float(q['K'])==5e5 and q['group']=='challenge':eq(float(q['peak']),208.56);eq(float(q['lift']),1232.27)
for path in ['REPORT.md','mount/REPORT.md','key/REPORT.md','pin/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith('../'):assert ((base/path).parent/k).exists(),k
print('summary, cross-links and record counts OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
