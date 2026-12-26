"""Join locked I11 axis map to the two I13 electrical tables. No writes to electrical files."""
import csv,sys,hashlib
from pathlib import Path
if not __debug__:raise RuntimeError('keep assertions enabled')
out=Path(__file__).resolve().parent
elec=out.parent/'electric'
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
axis=elec/'axis_refs.csv';feed=elec/'M_ankle.csv'
E=read(axis);M=read(feed);A=read(out/'mapping.csv')
assert len(E)==12 and len(A)==24
assert all(r['verified_polarity']==r['valid']==r['enable']=='0' for r in E)
results=[]
for a in A:
 e,=[r for r in E if r['axis']==a['axis']]
 assert [a[k] for k in ('board','logical','physical','bus')]==[e[k] for k in ('board','ch','physical','bus')]
 endpoints=[r for r in M if r['boardA']==e['board'] and r['scope']=='UNMATCHED_CORE']
 if e['board'] in ('R1','R3'):
  assert len(endpoints)==2 and all(not r['drive_endpoint'] for r in endpoints)
 else:assert not endpoints
 results.append(dict(**a,role=e['role'],scope=e['evidence'],unmatched_core=' '.join(r['refA']+'.'+r['pinA'] for r in endpoints),
                     axis_refs_sha=sha(axis),M_ankle_sha=sha(feed),status='OPEN'))
p=out/'electric_check.csv'
if '--write' in sys.argv:
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(results[0]));w.writeheader();w.writerows(results)
assert results==read(p)
print('checked',len(results),'logical mappings')
