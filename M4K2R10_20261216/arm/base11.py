from pathlib import Path
import hashlib,json,csv,numpy as np
p=Path('E:/Paraxis/M4K2R9_20261216')
h=lambda t:hashlib.sha256(t.read_bytes()).hexdigest().upper()
assert h(p/'SHA256.txt')=='294A1DC3B993ED4E397FD576630A6D13F6B7C3D65E78ABA2C788897F425A2FC1'
idx={r[66:]:r[:64]for r in (p/'SHA256.txt').read_text().splitlines()}
def read(k):
 assert h(p/k)==idx[k]
 return (p/k).read_text(encoding='utf-8-sig')
def data(k):return list(csv.DictReader(read(k+'.csv').splitlines()))
def save(k,t):
 with open(k+'.csv','w',encoding='utf-8-sig',newline='')as f:
  v=csv.DictWriter(f,fieldnames=list(t[0]));v.writeheader();v.writerows(t)
if __name__=='__main__':
 for f in ['beam10.py','bands.py','strip.py']:Path(f).write_text(read('interfaces/'+f),encoding='utf8')
 s=read('branch10.py').split(' for P0 in')[0].replace("sys.path.insert(0,str(k9/'interfaces'))",'').replace("Path('sections.json').read_text()","read('sections.json')")
 Path('case11.py').write_text("from base11 import read\nexports={}\n"+s+" exports[i]=(cases,dim,fl,mo,keys,R0,v,mom,ut)\n",encoding='utf8')
