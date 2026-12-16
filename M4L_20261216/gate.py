from pathlib import Path
import csv,math,hashlib,re,json
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='') as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
for tag in ('','B'):
 assert all(int(r['valid'])==1 and abs(float(r['delta']))<.001 for r in get('validated'+tag,370))
 assert min(float(r['d'])for r in get(tag+'fit',7352))>.199
 assert min(float(r['d'])for r in get(tag+'loom',160))>3.499
 assert max(abs(float(r['V']))for r in get(tag+'contacts',108))<1e-6
 assert all(float(r['toolV'])==float(r['V'])==0 for r in get(tag+'tools',48))
 assert max(float(r['bal'])for r in get(tag+'compare',54))<1e-4
 assert len(get(tag+'joint',13312))==13312
 assert abs(max(float(r['peak'])for r in get(tag+'peaks',832))-(.381471 if tag else 2.037519))<1e-5
 assert abs(sum(float(r['grams'])for r in get('frame'+tag,10))-109.875284-(429.968562 if tag else 284.680083))<1e-5
 assert all(float(r['railV'])>0 for r in get(tag+'withdraw',8))
assert sum(float(r['v64'])>2500 for r in get('Bwithdraw',8))==2
assert sum(float(r['hit'])>1e-6 for r in get('backtool2',216)if r['L']=='25' and r['sep']=='0')==36
assert sum(int(x['files'])for x in get('freeze',12))==1638
assert all(abs(float(x['dM']))<1e-6 for x in get('load/net',832))
assert len(get('load/cases',6656))==6656
assert len(get('mass/parts',384))==384
for path in ['REPORT.md','REPRO.md','service/REPORT.md','load/REPORT.md','mass/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith(('../','https://')):assert ((base/path).parent/k).exists(),k
print('L01 recorded geometry, load, mass, static comparisons, interference counterexamples, files OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
