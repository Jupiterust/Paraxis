from pathlib import Path
import hashlib,csv
k=Path('E:/Paraxis/M4K2R8_20261216')
for h,n in [l.split('  ',1)for l in (k/'SHA256.txt').read_text().splitlines()]:
 if n in ['chain.csv','chain9.py','edge9.py','forces.json','shoulder/full.csv','opening.csv','shop/P9E.step','shop/shop9.py']:
  assert hashlib.sha256((k/n).read_bytes()).hexdigest().upper()==h
# chain9.py and edge9.py use relative read paths for inputs. isolate public definitions only. 
chain=(k/'chain9.py').read_text(encoding='utf-8-sig').split('def calc(')[0].replace("readcsv('shoulder/full.csv')","readcsv(root9/'shoulder/full.csv')")
edge=(k/'edge9.py').read_text(encoding='utf-8-sig').split('out=[]')[0].replace('from chain9 import *','').replace("Path('forces.json')","(root9/'forces.json')")
Path('kernel.py').write_text("from pathlib import Path\nroot9=Path('E:/Paraxis/M4K2R8_20261216')\n"+chain+'\n'+edge,encoding='utf8')
from kernel import solve_part,readcsv,root9
data=readcsv(root9/'chain.csv')
lower=[x for x in readcsv(root9/'opening.csv')if x['n']=='24' and x['P']=='1200']
out=[]
for P in [1200,1200/.8075*1.05,(1200+15.8651090648*21.55)/.95*1.05+15.8651090648*11.55]:
 for a in lower:
  i=int(a['row']);r=solve_part(i,data[i],24,P,int(a['ecc']))
  if P==1200:
   for col in ['bolt','edge','pmax','arc']:assert abs(float(a[col])-r[col])<1e-5
  out.append(r)
 print('preload',P,'peak bolt',max(x['bolt']for x in out[-15:]),'peak pressure',max(x['pmax']for x in out[-15:]),'min edge',min(x['edge']for x in out[-15:]))
with open('upper.csv','w',encoding='utf-8-sig',newline='')as f: w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)



