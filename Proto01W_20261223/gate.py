from pathlib import Path
import csv,hashlib,collections
if not __debug__:raise RuntimeError
r=Path(__file__).resolve().parent
if (r/'SHA256.txt').exists():
 for t in (r/'SHA256.txt').read_text().splitlines():
  h,n=t.split('  ',1);assert h==hashlib.sha256((r/n).read_bytes()).hexdigest().upper()
a=list(csv.DictReader((r/'received.csv').open(encoding='utf-8-sig')))
assert len({t['tag']for t in a})==len(a)==114 and all(t['release']=='0'for t in a)
assert collections.Counter(t['result']for t in a)==dict(fail=95,partial=19)
print('PASS W33 114 receipts. No release.')
