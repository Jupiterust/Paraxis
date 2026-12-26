from pathlib import Path as P
import hashlib, json
r=P(__file__).resolve().parent
t=(r/'release.sha256').read_text().splitlines()
for row in t:
 h,n=row.split('  ',1)
 p=(r/n).resolve()
 if not p.is_relative_to(r) or hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError(n)
if json.loads((r/'ledger.json').read_text())['report']!=hashlib.sha256((r/'REPORT.md').read_bytes()).hexdigest():raise ValueError('report')
print('Verified',len(t),'records')
