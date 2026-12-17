from pathlib import Path
import csv,hashlib,re
p=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('require assertions')
def read(k):
 with (p/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'changes':8,'changesC':8,'J13B_fitted':36,'J13C_fitted':36,'L13B_E0':505,'L13C_E0':505,'scanC':3383,'checkHost':88,'pairs':708,'pairsC':708,'jointPairs':58,'jointPairsC':58,'accessC':56,'pathsC':472,'stopC':8,'thread':432,'annular':288,'ringcheck':288,'end':18,'tip':4,'fit':36,'fitLoss':30,'catch':18,'zones':3456,'shock':45,'pinCheck':18,'frame/balance':324,'frame/wing':380,'frame/retain':64,'frame/contact':328,'arm/stress':381,'audit':381,'jointCheck':2,'hub/j13':144,'hub/j13_rot':144,'hub/j13_retract':144,'hub/j13_mesh':18,'budget':7}.items():
 assert len(read(k))==n,(k,len(read(k)))
for k in ('L13B_E0','L13C_E0','J13B_fitted','J13C_fitted'):
 r=read(k)
 assert len({x['id']for x in r})==len(r)and max(abs(float(x['delta'])) for x in r)<1e-7
for k in ['pairs','pairsC','jointPairs','jointPairsC','checkHost','frame/contact']:
 assert max(abs(float(t['V'])) for t in read(k))<1e-6,k
assert .456<min(float(x['gap'])for x in read('checkHost'))<.457
assert len({x['scene']for x in read('scanC')})==11 and max(abs(float(x['common'] or 0))for x in read('scanC'))<1e-6
for x in read('accessC'):
 assert (float(x['worst'])>1e-6)==(x['tag'].endswith(('1.0)','1.5)'))or x['station'][1]=='C' and x['tag']=='driver11')
for x in read('stopC'):assert (float(x['V'])>1e-7)==(x['u']=='.177'or x['u']=='0.177') and float(x['pin'])<1e-7
for k,cols in [('audit','eq gap comp pk minG minF'),('ringcheck','Perr Merr'),('pinCheck','err'),('shock','balance'),('jointCheck','bal p line moment')]:
 assert max(abs(float(t[c]))for t in read(k) for c in cols.split())<1e-7,k
assert [int(a['openRoot'])for a in read('end')[:6]]==[24,24,24,14,12,4]
assert abs(float(read('budget')[-2]['m220'])+26.9782459016)<1e-6
for f in p.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://' in s:continue
  q=(f.parent/s).resolve()
  if p in q.parents:assert q.is_file(),s
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for row in lines:
  h,f=row.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
print('PASS L13 archive checks')

