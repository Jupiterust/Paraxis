from pathlib import Path
import csv,hashlib
if not __debug__:raise RuntimeError()
p=Path(__file__).resolve().parent
if (p/'SHA256.txt').exists():
 for line in (p/'SHA256.txt').read_text().splitlines():
  h,fn=line.split('  ',1)
  assert hashlib.sha256((p/fn).read_bytes()).hexdigest().upper()==h
t=list(csv.DictReader((p/'inputs.csv').open(encoding='utf-8-sig')))
assert len({r['relative']for r in t})==len(t)==25
assert any(r['relative']=='M5F65_20261220/M5F65_review.zip' and r['sha256']=='1E51D9EE20F2D2321A18B3BF5B3116D3F6DD65D30F8C560D11E79CCF69978964' for r in t)
for doc in ['REPORT.md','JP.md']:
 s=(p/doc).read_text('utf-8-sig')
 assert all(w in s for w in ['M5-F65','M5-F66','暂缓','阶段性归档','十二轴动力资源联合优化专项'])
print('PASS M5-F65 archive')
