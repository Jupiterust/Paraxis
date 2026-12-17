from pathlib import Path
import hashlib,re,csv
if not __debug__:raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for name,n in [('assembly_pairs',476),('audit',54),('history',208),('results',396),('flex',192),('challenge',360),('thermal',100),('budget',38),('eye6',240),('section',1200),('ports',1680),('lock6',60),('hub/J6',20),('hub/J6R',10),('hub/touch',138),('hub/touchR',70),('hub/paths2',102),('hub/stress',352),('lock/retain',32),('lock/fit',96),('lock/access',160),('lock/contact',184),('tray/guide',31),('tray/gsweep',32736)]:
 assert len(read(name))==n,name
for n in ['assembly_pairs','hub/touch','hub/touchR','lock/access','lock/contact']:
 assert max(abs(float(a['V']))for a in read(n))<1e-6
for x in ['M','U']:
 r=read('L06'+x+'_E0')
 assert len(r)==len({i['id']for i in r})==505 and max(abs(float(i['delta']))for i in r)<3e-6
 mass=613.1865404449226+sum(float(i['change_g'])for i in r)
 for i in read('budget'):
  if i['tag']==x:assert abs(651.4067310517646-mass+float(i['credit'])-40-float(i['m220']))<1e-6
for k,lim in [('tip',1e-9),('F',1e-5),('work',1e-8),('closure',1e-8),('balance',1e-5)]:
 assert max(float(r[k])for r in read('audit'))<lim
assert sum(int(i['n'])for i in read('audit'))==936
assert sum(int(i['hit'])for i in read('results')if i['tag']=='nom' and i['mask']=='15' and i['flip']=='1')==50
assert sum(int(i['hit'])for i in read('challenge')if i['label']=='nom'and i['scale']=='0.25')==42
assert min(float(i['rad'])for i in read('thermal') if abs(int(i['dt']))<=40)>.0078
for f in p.rglob('*.md'):
 for k in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  v=(f.parent/k).resolve()
  if p in v.parents:assert v.is_file(),k
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
else:print('no release manifest in working copy')
print('PASS local archive checks')
