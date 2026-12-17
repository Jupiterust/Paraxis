from pathlib import Path
import hashlib,re,csv,math
p=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
def read(k):
 with (p/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
counts={'assembly':2592,'lead':1152,'pre':44,'helixGrid':18,'envelope':18,'retained':216,'window':108,'loadedFit':5184,'reinstall':2304,'states':32,'matchSummary':8,'audit':36,'energy':36,'catch':42,'zones':5376,'allocation':16,'removed':4,'budget':8,'diff':144,'elastic/elastic':1296,'elastic/stick':1296,'elastic/grid':18,'elastic/edge':12,'elastic/audit':360,'thread/geometry':9,'thread/equivalent':3,'thread/solve':10368,'thread/test':1296,'thread/grid':54,'thread/fine':1080,'service/repeat':66,'service/insert':42,'service/grades':168,'service/motion':216,'service/summary':9,'service/center':32,'service/wear':27,'service/strip':45}
for key in ('A','B','C','D','D35'):
 counts['J15'+key+'_fitted']=36
 counts['jointPairs'+key]=30 if key=='D35'else 58
 if key in ['A','B','C']:counts['changes15'+key]=8
 if key in ['B','C','D']:
  counts['L15'+key+'_E0']=505
  counts['pairs15'+('' if key=='B'else key)]=78
  counts['scan'+key]=3383
for k,n in counts.items():
 r=read(k);assert len(r)==n,(k,len(r))
 if k.startswith(('J15','L15','changes')):
  assert len({a['id']for a in r})==n and max(abs(float(a['delta']))for a in r)<1e-6 and (p/(k+'.step')).is_file()
 if k.startswith(('jointPairs','pairs')):assert max(abs(float(a['V']))for a in r)<1e-6
 if k.startswith('scan'):assert len(set(a['scene']for a in r))==11 and max(abs(float(a['common']or 0))for a in r)<1e-6
 if k in ('assembly','lead','helixGrid','reinstall'):assert max(abs(float(a['res']))for a in r)<2e-6
for k,col,tol in [('audit','bal',2e-6),('audit','law',1e-7),('diff','error',1e-6),('energy','err',1e-7),('catch','energy',1e-7),('catch','bal',1e-7),('elastic/audit','cap',1e-6)]:
 assert max(abs(float(a[col]))for a in read(k))<tol
for a in read('audit'):assert (p/a['file']).exists()
for a in read('service/repeat'):
 assert abs(float(a['deg'])-.72*float(a['d']))<1e-9
 assert abs(float(a['afterIndex'])-max(0,2.5-(float(a['d'])+float(a['h']))/float(a['C'])))<1e-9
for a in read('service/insert'):
 t=float(a['tol']);assert abs(float(a['anyUpper'])-math.degrees(math.atan((15-t)/5050)+math.atan((20-t)/7400)))<1e-7
for a in read('thread/equivalent'):
 d=float(a['d']);assert abs((11/16*.5-d+float(a['cutTurns'])*.5)-float(a['h']))<1e-8
for a in read('removed'):assert abs(float(a['removed'])-float(a['predicted']))<1e-6
for a in read('matchSummary'):
 v=[r for r in read('reinstall')if all(a[k]==r[k]for k in ['Et','h','deg'])]
 assert len(v)==288 and sum(float(r['pin'])<0 for r in v)==int(a['noGuarantee'])
 for col,s,func in [('minP','ps',min),('maxP','p0',max),('minFit','pin',min),('line','line',max)]:
  assert abs(float(a[col])-func(float(r[s])for r in v))<1e-8
assert abs(float(read('budget')[-2]['m220'])+28.982)<.001
print(len(counts),'tables checked')
for f in p.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://'in s:continue
  q=(f.parent/s).resolve()
  if p in q.parents:assert q.is_file(),s
if (p/'SHA256.txt').exists():
 rows=(p/'SHA256.txt').read_text().splitlines()
 for line in rows:
  h,k=line.split('  ',1);assert hashlib.sha256((p/k).read_bytes()).hexdigest().upper()==h,k
 print(len(rows),'SHA256 match')
print('PASS L15 archive checks')
