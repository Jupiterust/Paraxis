from pathlib import Path
import csv,hashlib,zipfile
root=Path('E:/Paraxis')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
q=[]
for p in sorted(root.glob('M4K*_20261216')):
 src=p/'SHA256.txt'
 w=[r.split('  ',1)for r in src.read_text(encoding='utf-8-sig').splitlines()]
 for h,k in w:assert sha(p/k)==h.upper(),k
 extra=set(x.relative_to(p).as_posix()for x in p.rglob('*') if x.is_file())-{k for h,k in w}-{'SHA256.txt'}
 assert len(extra)==1,extra
 z=p/extra.pop()
 with zipfile.ZipFile(z)as zz:assert zz.testzip()is None
 q.append(dict(dir=p.name,files=len(w),sha=sha(src),archive=z.name,archive_sha=sha(z)))
print(len(q),sum(x['files']for x in q))
with open('freeze.csv','w',encoding='utf-8-sig',newline='')as f:
 w=csv.DictWriter(f,list(q[0]));w.writeheader();w.writerows(q)
