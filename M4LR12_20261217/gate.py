from pathlib import Path
import csv,hashlib,re
p=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('require assertions')
def read(k):
 with (p/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'J12M':20,'J12S':20,'J12G':4,'J12M_fitted':36,'J12S_fitted':36,'J12G_fitted':40,'L12M_E0':505,'L12S_E0':505,'scanM':3389,'scanS':3386,'host':88,'hostG':44,'assembly_pairs':470,'short_pairs':470,'rivetPairs':28,'shortRivetPairs':28,'movesS':52,'accessS':40,'pathsS':327,'guards':28,'sweepG':30,'tiltG':72,'recess':144,'stop':28,'hub/beam':45,'hub/zones':4608,'hub/impact':12,'hub/edges':36,'frame/wing':285,'frame/tilt':144,'frame/retain':64,'frame/contact':328,'arm/stress':1050,'arm/contact24':15,'arm/contact32':120,'arm/contact40':15,'audit':150,'joint':336,'rock':336,'budget':10,'pinCheck':36}.items():
 assert len(read(k))==n,(k,len(read(k)))
for k in ['L12M_E0','L12S_E0','J12G_fitted','J12S_fitted','J12M_fitted']:
 r=read(k);assert len({x['id']for x in r})==len(r)and max(abs(float(x['delta'])) for x in r)<1e-7
for k in ('scanS','scanM'):
 hits=[t for t in read(k)if float(t['common']or 0)>1e-6]
 assert len({x['scene'] for x in read(k)})==11 and len(hits)==(5 if k=='scanM' else 0)
for k in ['assembly_pairs','short_pairs','guards','sweepG','host','hostG','rivetPairs','shortRivetPairs','frame/contact']:
 assert max(abs(float(t['V'])) for t in read(k))<1e-6,k
assert .456<min(float(x['gap'])for x in read('host'))<.457
assert sum(float(x['worst'])>1e-6 for x in read('accessS'))==16
for t in read('stop'):
 assert (float(t['V'])>1e-8)==(float(t['u']) in [.513,.141,.217])
for x in read('audit'):
 assert max(float(x[k]) for k in ['inEq','outEq','qerr','comp'])<1e-7 and min(float(x[k])for k in ['fmin','gmin'])>-1e-7
assert max(float(x['err'])for x in read('pinCheck'))<1e-7
assert max(float(x['law'])for x in read('joint'))<1e-5
assert max(float(x['err'])for x in read('rock'))<1e-5
b={x['name']:float(x['net'])for x in read('budget')}
assert abs(b['L12S+G']-b['L12S']-.00785*sum(float(x['V'])for x in read('J12G')))<1e-6
for f in p.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  q=(f.parent/s).resolve()
  if p in q.parents:assert q.is_file(),s
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
print('PASS L12 archive checks')
