from pathlib import Path
import hashlib
p=Path('E:/Paraxis/M4K2R8_20261216')
digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert digest(p/'SHA256.txt')=='A4F462E9C69D17393D5CB780D956AAC2484B726EB7F479E7B758A0683CDDA58B'
idx={r[66:]:r[:64] for r in (p/'SHA256.txt').read_text().splitlines()}
def read(k):
 path='interfaces/'+k
 assert digest(p/path)==idx[path]
 return (p/path).read_text(encoding='utf-8-sig')
if __name__=='__main__':
 for v in ['src.py','strip.py']:Path(v).write_text(read(v))
 for v in ['pin9.csv','key9.csv','beam.py','keys.py','pins.py','verify9.py']:read(v)

