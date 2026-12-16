import csv,hashlib,re,json
from pathlib import Path
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='')as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def peak(r,k):return max(abs(float(x[k]))for x in r)
for k,n,w in [('Apairs',749,'volume'),('corepairs',195,'v'),('Avolume',176,'delta'),('servicePairs',231,'v'),('head/pairs',122,'overlap'),('head/access',60,'vol'),('mix',6408,'res'),('stops',6,'clash'),('tool',48,'v')]:assert peak(get(k,n),w)<1e-6
q=get('mix',6408)
assert min(float(x['edge'])for x in q)>7.69 and abs(peak(q,'bolt')-2240.667655)<.0001 and abs(peak(q,'pmax')-244.626266)<.0001
assert len(json.loads((base/'mix.json').read_bytes()))==6408
assert sum(int(x['fail']) for x in get('arm/face11',24))==8
assert sum(int(x['n']) for x in get('arm/pin11',120))==297000
assert min(float(x['d'])for x in get('driver',132))>.049999
for k,n in [('head/front',24),('head/tools',222),('ties/pitch',54),('ties/window',2592),('window11',72),('plate',18),('arm/arm11',288),('arm/pinCheck',360),('holder',24)]:get(k,n)
assert 'A1 checks OK'in (base/'audit.log').read_text(encoding='utf-8-sig')
w=get('K11H_fit',26576)
assert min(float(x['d'])for x in w)>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
assert '66 renders OK' in (base/'render.log').read_text(encoding='utf-8-sig')
for path in ['REPORT.md','head/REPORT.md','arm/REPORT.md','ties/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith(('../','https://')):assert ((base/path).parent/k).exists(),k
print('K11H records, residuals, peaks and references OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
