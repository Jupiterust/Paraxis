from pathlib import Path
import hashlib,csv
rows=[]
for path,names in [('M4LR9_20261217','arm/fine9.py arm/q9.py arm/LQC2.step arm/QC2_2.4.npz arm/fineQC2_2.4.npz'),('M4LR7_20261217','arm/fe.py arm/mount.json'),('M4K2_20261216','final_profile.json'),('', '../eyes10.csv')]:
 d=Path('E:/Paraxis')/path if path else Path('.')
 for name in names.split():
  p=d/name
  h=hashlib.sha256(p.read_bytes()).hexdigest().upper()
  source=d/'SHA256.txt'
  matches=[line.split('  ')[0].upper() for line in source.read_text(encoding='utf-8-sig').splitlines() if line.endswith('  '+name)] if source.is_file() else []
  if matches:assert matches==[h],(p,h,matches)
  rows.append([p.as_posix(),p.stat().st_size,h,'matched' if matches else 'located'])
with open('inputs.csv','w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['source','bytes','sha256','SHA256_txt']);w.writerows(rows)

