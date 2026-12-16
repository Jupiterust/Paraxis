from pathlib import Path
import numpy as np
import csv,hashlib,json
base=Path("E:/Paraxis/M4K2R6_20261216")
manifest=base/'SHA256.txt'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest().upper()
assert sha(manifest)=='9D2F601F21193283507340A704C7AEC177B7902D6E3DE2D2F05045441EB75C75'
h={r[66:]:r[:64]for r in manifest.read_text().splitlines()}
for f in ['dp/calc.py','dp/secondary.csv','dp/REPORT.md','dp/summary.csv']:
 assert h[f]==sha(base/f)
src=(base/'dp/calc.py').read_text().split("if __name__==")[0]
src=src.replace("v[:,:,1]+=dy;","v[:,:,0]+=np.array([ax-skew/2,ax+skew/2]);v[:,:,1]+=dy;")
assert src.count('ax-skew')==1
Path('offset8.py').write_text(src.replace('if it>5 and sum(err>1e-6)<4:break','if it>5 and sum(err>1e-6)==0:break'))

