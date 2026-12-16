import csv,hashlib,re,json
from pathlib import Path
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='')as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def peak(r,k):return max(abs(float(x[k]))for x in r)
for k,n,w in [('Apairs',749,'volume'),('corepairs',195,'v'),('shop/pairs9',39,'vol'),('shop/reach',24,'hit'),('Avolume',176,'delta'),('shoulder/summary',200,'res'),('opening',135,'res'),('chain',960,'res')]:assert peak(get(k,n),w)<1e-6
w=get('K09E_fit',26576)
assert min(float(x['d'])for x in w)>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
assert '66 renders OK' in (base/'render.log').read_text(encoding='utf-8-sig')
for k,n in [('before',1038),('after',1038),('interfaces/keyWitness9',264),('interfaces/pinWitness9',288),('shoulder/full',14080),('shoulder/partial',1200)]:get(k,n)
assert sum(int(x['n'])for x in get('interfaces/pin9',96))==237600
assert sum(int(x['N'])for x in get('interfaces/key9',44))==123904
assert len(json.loads((base/'forces.json').read_bytes()))==960
assert sum(float(x['edge'])<0 for x in get('chain',960))==4
assert abs(peak(get('chain',960),'P')-1112.19772)<1e-4
for p,f in [(900,.777095),(1100,.988167),(1200,1)]:
 a=[v for v in get('opening',135) if int(v['P'])==p and int(v['n'])==24]
 assert len(a)==15 and abs(min(float(q['arc'])for q in a)-f)<1e-5
for path in ['REPORT.md','shop/REPORT.md','interfaces/REPORT.md','shoulder/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith('../'):assert ((base/path).parent/k).exists(),k
print('K09E records, residuals, peaks and references OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
