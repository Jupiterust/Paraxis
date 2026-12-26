from pathlib import Path
import hashlib,csv,json,math
p=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Run without -O')
def rows(k):
 with (p/k).open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def v(tab,k):return [float(t[k]) for t in tab]
def near(a,b):assert abs(a-b)<1e-7,(a,b)
signed=set()
if (p/'SHA256.txt').exists():
 for line in (p/'SHA256.txt').read_text().splitlines():
  s,k=line.split('  ',1);q=p/k
  assert k not in signed and q.resolve().is_relative_to(p) and hashlib.sha256(q.read_bytes()).hexdigest().upper()==s,k
  signed.add(k)
 assert signed=={'inputs.csv','REPORT.md','JP.md','gate.py','check_sources.py','prepare.py'}
assert len(rows('inputs.csv'))==28
assert all('V0'+str(i) in (p/'REPORT.md').read_text('utf-8-sig') for i in range(1,7))
print('freeze PASS',len(signed))
