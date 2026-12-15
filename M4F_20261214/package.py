from pathlib import Path
import zipfile,hashlib,json
d=Path('E:/Paraxis/M4F_20261214')
files=[p for p in sorted(d.rglob('*')) if p.is_file() and p.name not in ('M4F_review.zip','SHA256.txt')]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
with zipfile.ZipFile(d/'M4F_review.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in files:z.write(p,p.relative_to(d).as_posix())
with zipfile.ZipFile(d/'M4F_review.zip') as z: assert z.testzip() is None
lines=''.join(f'{sha(p)}  {p.relative_to(d).as_posix()}\n' for p in files)
(d/'SHA256.txt').write_text(lines+f'{sha(d/"M4F_review.zip")}  M4F_review.zip\n',encoding='utf8')
print(len(files), (d/'M4F_review.zip').stat().st_size,sha(d/'M4F_review.zip'))
