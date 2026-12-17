from pathlib import Path
import csv,hashlib,re
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('assertions required')
from functools import lru_cache
@lru_cache(None)
def read(k):
 with (root/(k+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
expected={'aisle': 341, 'audit': 18, 'budget': 3, 'freeCouple': 288, 'initCouple': 12, 'J18C_fitted': 36, 'J18D_fitted': 36, 'J18N_fitted': 36, 'joint': 36, 'jointPairsC': 90, 'jointPairsD': 90, 'jointPairsN': 90, 'keys/bridge': 72, 'keys/fit': 288, 'keys/nom': 26, 'keys/pad': 486, 'keys/toe': 18, 'L18C_E0': 505, 'L18N_E0': 505, 'loadedCouple': 3456, 'pairs18C': 110, 'pairs18N': 110, 'ring/access': 240, 'ring/lever': 216, 'ring/lip': 648, 'ring/seat': 72, 'runout': 30, 'scanC': 3406, 'scanN': 3404, 'serviceC': 89, 'serviceD': 89, 'serviceN': 89, 'shock': 36, 'side': 192, 'sideCheck': 12, 'spring/audit': 16, 'spring/free': 1200, 'spring/freeFine': 192, 'spring/freeReset': 288, 'spring/init': 240, 'spring/initFine': 24, 'spring/initReset': 24, 'spring/loaded': 14400, 'spring/loadedFine': 2304, 'spring/loadedReset': 3456, 'spring/simple': 360, 'spring/summary': 33, 'stock': 96}
for k,n in expected.items():
 r=read(k);assert len(r)==n,(k,n,len(r))
 if k.startswith(('J18','L18')):
  assert len(set(t['id']for t in r))==n and (root/(k+'.step')).read_bytes().rstrip().endswith(b'END-ISO-10303-21;')
  assert max(abs(float(t['delta']))for t in r)<1e-6
 if k.startswith(('jointPairs','pairs18')):
  assert all(0<=float(t['V'])<=1e-6 for t in r)
 if k.startswith('scan'):
  assert len(set(t['scene']for t in r))==11 and sum(bool(t['common']) for t in r)==88
  assert all(0<=float(t['common']or 0)<=1e-6 for t in r)
 if k.startswith('service'):
  for t in r:
   assert (float(t['volume'])>1e-6)==(t['case']=='unspread' or (t['case']=='endplay' and float(t['z'])>.04))
 if k.startswith(('spring/loaded','loadedCouple','freeCouple','initCouple','spring/free','spring/init')):
  assert max(abs(float(t['res']))for t in r)<2e-6 and max(abs(float(t['kin']))for t in r)<1e-9
for t in read('audit'):
 assert float(t['eq'])<2e-6 and float(t['law'])<1e-7 and (root/t['file']).is_file()
assert all(float(t['V'])<1e-6 for t in read('aisle')if float(t['R'])<=9)
assert {t['key']for t in read('aisle')if float(t['R'])==12 and float(t['V'])>1e-6}==set(('LC','LD','RC','RD'))
assert all(float(t['volume'])<1e-6 for t in read('sideCheck')if float(t['half'])==7)
assert sum(int(t['n']) for t in read('joint'))==23616
for t in read('joint'):
 a=[q for q in read(t['source'])if q['mode']==t['mode'] and q['typ']==t['typ']]
 assert int(t['n'])==len(a) and min(float(q['ret'])for q in a)==float(t['lowR']) and min(float(q['P'])for q in a)==float(t['lowP']) and max(float(q['P'])for q in a)==float(t['highP'])
assert abs(float(read('budget')[0]['vsW'])-1.26812)<1e-5
assert all(abs(float(t['interference']))<1e-7 for t in read('stock')if t['grid']=='1440' and t['W']=='0.215')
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
print('PASS L18 archive checks')

