import csv,hashlib,re,json
from pathlib import Path
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='')as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def peak(r,k):return max(abs(float(x[k]))for x in r)
for k,n,w in [('Apairs',749,'volume'),('corepairs',195,'v'),('shop/pairs10',39,'vol'),('shop/plunge',48,'hit'),('shop/tool10',60,'hit'),('thread/geom',108,'volume'),('Avolume',176,'delta'),('servicePairs',231,'v'),('fronttool',24,'volume'),('thread/upper',45,'res'),('stiff',24,'res'),('refine',30,'res')]:assert peak(get(k,n),w)<1e-6
assert abs(peak(get('refine',30),'bolt')-2230.15615)<1e-4
assert min(float(t['d'])for t in get('driver',132))>.049999
a=[q for q in get('access',348)if float(q['volume'])>1e-6]
assert len(a)==6 and all(q['tool']=='rear' and q['obstacle']=='F1_0' for q in a)
assert sum(int(r['n']) for r in get('shop/shellcheck',60))==1632
assert sum(float(r['minP'])<0 and r['p']=='700'for r in get('face',5632))==202
assert all(float(r['minP'])>0 for r in get('face',5632) if r['p'] in ('1250','1600'))
assert len(json.loads((base/'branch_raw.json').read_bytes()))==288
assert 'A1 independent arithmetic checks OK'in (base/'audit.log').read_text(encoding='utf-8-sig')
w=get('K10A_fit',26576)
assert min(float(x['d'])for x in w)>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
assert '66 renders OK' in (base/'render.log').read_text(encoding='utf-8-sig')
for k,n in [('shop/stress10',372),('thread/teeth',54),('sections',384),('interfaces/keyWitness10',128),('interfaces/pinWitness10',576)]:get(k,n)
assert sum(int(x['n'])for x in get('interfaces/pin10',144))==356400
assert sum(int(x['solves'])for x in get('interfaces/key10',32))==360448
for path in ['REPORT.md','shop/REPORT.md','interfaces/REPORT.md','thread/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith('../'):assert ((base/path).parent/k).exists(),k
print('K10A records, residuals, peaks and references OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
