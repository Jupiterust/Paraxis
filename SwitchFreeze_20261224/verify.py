"""Read-only verification against the original files and F-drive copies."""
import csv,hashlib,json,zipfile
from pathlib import Path
D=Path(__file__).resolve().parent
R=D.parent
B=Path('F:/Paraxis_Backups')
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest().upper()
def check():
 rows=[]
 for i in range(1,11):
  k='Switch%02d'%i
  path=R/(k+('_20261223' if i<3 else '_20261224'))
  z=path/(k+'_review.zip')
  backup,=B.glob(path.name+'_*')
  dep=json.loads((backup/'receipt.json').read_text(encoding='utf-8-sig'))
  h=sha(z)
  assert sha(backup/z.name)==h==dep['sha256'].upper() and z.stat().st_size==dep['size'],k
  m=path/'SHA256.txt'
  names=set()
  for row in m.read_text(encoding='utf-8-sig').splitlines():
   sig,n=row.split('  ',1)
   assert n not in names and (path/n).resolve().is_relative_to(path) and sig.upper()==sha(path/n),(k,n)
   names.add(n)
  with zipfile.ZipFile(z) as f:
   assert len(f.namelist())==len(names)+1 and set(f.namelist())==names|{'SHA256.txt'} and f.read('SHA256.txt')==m.read_bytes(),k
   assert f.testzip() is None,k
  rows.append([k,path.name,len(names),sha(m),z.stat().st_size,h,(backup/z.name).as_posix()])
  print(k,len(names),'PASS',flush=True)
 with (R/'Switch10_20261224/frozen09.csv').open(encoding='utf-8-sig')as f:
  data=list(csv.DictReader(f))
  assert len(data)==4 and all(sha(Path(x['file']))==x['sha256'].upper()for x in data)
 return rows
if __name__=='__main__':
 rows=check()
 with (D/'archives.csv').open(encoding='utf-8-sig')as f:assert list(csv.reader(f))[1:]==[[str(x) for x in row]for row in rows]
