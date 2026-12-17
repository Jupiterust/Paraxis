from pathlib import Path
import hashlib,csv,re,sys
if not __debug__: sys.exit('Run without -O')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
for name,n in [('fit',7352),('against',56),('touch',460),('loom',160),('lock/retain',32),('tray/lock',31),('tray/paths',260),('tray/sweep',32736),('motor/recover',4),('motor/cases',6656),('cases',192),('stops',384),('contact',384),('eyes',1536),('press',32),('budget',56),('trade',704),('maxima',44),('summary',276),('float',120),('port',32),('joint',64),('locks',12)]:
 assert len(read(name))==n,name
for name,key,lim in [('against','V',0),('touch','hit',0),('port','balance',1e-5)]:
 assert max(abs(float(r[key])) for r in read(name))<=lim
assert len(set(i['scene'] for i in read('fit')))==11
for name,lim in [('fit',.1999),('loom',1.0999)]:assert min(float(r['d'])for r in read(name))>lim
for tag,mass in [('I',613.18654044),('V3',622.13089115)]:
 for tail,n in [('',106),('_E0',497)]:
  t=read('L05'+tag+tail)
  assert len(t)==len(set(i['id'] for i in t))==n
  assert max(abs(float(i['delta']))for i in t)<.001
  g=sum(float(i['g']or 0)for i in t)-109.87528411650112
  if not tail:g+=sum(float(i['g'])for i in read('tray/lock')[5:])
  assert abs(g-mass)<1e-6
 for r in read('budget'):
  if r['tag']==tag: assert abs(float(r['remaining'])-(651.4067310517646-mass-4*(int(r['drive'])-210)+float(r['credit'])))<1e-6
key=lambda r:tuple(r[k]for k in ['tag','mask','pose','gap'])
t={key(r):r for r in read('stops')}
assert len(t)==384
for r in read('contact'):
 s=t[key(r)]
 assert max(abs(float(r[k])-float(s[v]))for k,v in [('N','Nmax'),('E','E'),('F','maxF')])<1e-5
 if r['tag'] in ['I','V3'] and r['mask'] in ('6','14'):assert float(r['N'])==0
for f in p.rglob('*.md'):
 for k in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  a=(f.parent/k).resolve()
  if p in a.parents: assert a.is_file(),k
manifest=p/'SHA256.txt'
if manifest.exists():
 lines=manifest.read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
else:print('working copy only, manifest absent')
print('PASS file and scope checks')
