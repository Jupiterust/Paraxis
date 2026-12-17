from pathlib import Path
import csv,hashlib,re
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
from functools import lru_cache
@lru_cache(None)
def read(k):
 with (root/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
expected={'drift': 7, 'feed': 10, 'hexAudit': 19, 'jig': 90, 'joint/bounds': 36, 'joint/bounds_arc': 18, 'joint/cases': 18, 'lower': 10, 'pair19': 630, 'pickup': 96, 'sample': 23, 'seat/directions': 72, 'seat/edge': 2304, 'seat/edgeInit': 12, 'seat/edgeRest': 192, 'seat/grid': 27, 'seat/gridInitial': 9, 'seat/gridRest': 27, 'seat/loaded': 8064, 'seat/rest': 672, 'seat/sectors': 216, 'seat/shoulder': 32, 'seat/summary': 9, 'seat/zero': 36, 'seated': 10, 'shoulderAudit': 11, 'stations': 36, 'stroke': 64, 'tool/bounds': 56, 'tool/clock': 88, 'tool/flex': 36, 'tool/frame': 12, 'tool/sweep': 464, 'transfer': 324}
for k,n in expected.items():
 r=read(k);assert len(r)==n,(k,n,len(r))
 if k in ('feed','lower','seated'):
  assert (root/(k+'.step')).read_bytes().rstrip().endswith(b'END-ISO-10303-21;') and len({t['id']for t in r})==10
  assert max(abs(float(t['delta']))for t in r)<1e-6
for t in read('hexAudit'):
 assert (root/t['file']).is_file() and max(float(t[k])for k in ['node','eq','work','dv','law'])<1e-5
for t in read('joint/cases'):
 assert (root/'joint'/t['file']).is_file() and max(abs(float(t[k]))for k in ['force','moment','res','energy'])<1e-5
for t in read('shoulderAudit'):
 assert (root/'seat'/t['file']).is_file() and max(float(t[k])for k in ['law','eq'])<2e-6
assert all(float(t['V'])<1e-6 for t in read('jig'))
assert all((float(t['V'])>1e-6)==(float(t['theta'])>=1.5)for t in read('drift'))
for k in ['LC','LD','RC','RD']:
 q=[t for t in read('tool/bounds') if t['k']==k and t['sign']=='1'and t['case']in ['tips','ringSeat','arm5','ringFeed','ringClose']]
 assert len(q)==5 and not any(t['block']for t in q)
assert all(max(float(t['key_eq']),float(t['dog_eq']))<1e-6 for t in read('pair19'))
assert [int(t['open']) for t in read('stations')if t['mode']=='nom']==[288,0,0,233]
assert all(not t['value'] for t in read('sample'))
print(len(expected),'tables checked')
for f in root.rglob('*.md'):
 for s in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  if '://'in s:continue
  q=(f.parent/s).resolve()
  if root in q.parents:assert q.is_file(),s
if (root/'SHA256.txt').exists():
 rows=(root/'SHA256.txt').read_text().splitlines()
 for line in rows:
  h,k=line.split('  ',1);assert hashlib.sha256((root/k).read_bytes()).hexdigest().upper()==h,k
 print(len(rows),'SHA256 match')
print('PASS L19 archive checks')

