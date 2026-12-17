from pathlib import Path
import csv,hashlib,re
p=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('require assertions')
def read(k):
 with (p/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'changes14':8,'J14C_fitted':36,'L14C_E0':505,'scanC':3383,'pairs14':78,'jointPairs':58,'geometry':60,'coupled':432,'settled':192,'span':81,'vary':72,'trade':336,'grid':8,'summary14':40,'fit14':108,'phase14':672,'replay':6,'tip':4,'catch':18,'zones':3456,'shock':45,'pinCheck':18,'frame/balance':270,'frame/key14':16,'arm/stress':990,'arm/replay13':141,'audit':990,'jointCheck':2,'hub/j14':144,'hub/j14_rigid':144,'hub/j14_set':288,'hub/j14_extra':48,'hub/j14_rigid_extra':48,'hub/j14_mesh':8,'hub/j14_check':680,'diff':8}.items():
 assert len(read(k))==n,(k,len(read(k)))
for k in ['changes14','J14C_fitted','L14C_E0']:
 r=read(k);assert len({a['id']for a in r})==len(r)and max(abs(float(x['delta']))for x in r)<1e-7
for k in ('pairs14','jointPairs'):assert max(abs(float(t['V']))for t in read(k))<1e-6
for t in read('geometry'):assert (abs(float(t['V']))>1e-6)==(t['test']in ['pin0.825','land0.006'])
assert len({x['scene']for x in read('scanC')})==11 and max(abs(float(x['common']or 0))for x in read('scanC'))<1e-6
for k,cols in [('audit','eq gap comp pk minG minF'),('pinCheck','err'),('shock','balance'),('jointCheck','bal p line moment'),('replay','eq')]:
 assert max(abs(float(t[c]))for t in read(k)for c in cols.split())<1e-7,k
for k in ['coupled','settled','span','vary','trade','grid']:
 assert max(float(a['res'])for a in read(k))<2e-6
for a in read('coupled'):assert (float(a['Q'])>0)==(float(a['gap'])==0)
s=[t for t in read('summary14') if t['batch']=='coupled'and float(t['gap_um'])==5]
assert [int(t['capLift'])for t in s]==[12,6,0,0,0,0]
assert abs(float(read('budget')[-2]['m220'])+29.17358178)<1e-6
a=read('arm/stress')
n=0
for t in a:
 if float(t['a'])==float(t['b'])==0:continue
 n+=1
 idx=int(t['column'])//22*22
 o=next(z for z in a[idx:idx+22] if z['ci']==t['ci']and float(z['a'])==float(z['b'])==0)
 assert float(t['angle'])>float(o['angle'])
assert n==855
b=read('frame/balance')
for band,expect in [('end',0),('window',40)]:
 def cases(s):return {tuple(t[j]for j in ['withdrawal','k','K','q_mrad']):float(t['A_peak'])for t in b if t['band']==band and t['style']==s}
 u,v=cases('R13'),cases('R14')
 assert len(u)==len(v)==54 and sum(v[j]>u[j]for j in u)==expect
for f in p.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://'in s:continue
  q=(f.parent/s).resolve()
  if p in q.parents:assert q.is_file(),s
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for row in lines:
  h,f=row.split('  ',1);assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
print('PASS L14 archive checks')

