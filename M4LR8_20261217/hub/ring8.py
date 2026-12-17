import csv
from math import pi
rows=[];stored={}
for r in csv.DictReader(open('../eyesP.csv',encoding='utf-8-sig')):
 if r['tag'] not in ('PN','PS','PE','PF','P_smallSoft','P_tightSoft'):continue
 name=r['motor'][0]+r['part'][0]; k=(r['tag'],r['ix'],r['mirror'],name)
 F=float(r['Fx'])
 if r['part'][1]=='2':stored[k]=F;continue
 g=stored.pop(k);z=float(r['slide']);d=float(r['drag'])
 q=F-(d if z>0 else -d) if abs(z)>1e-8 else (0 if name[0]=='L' else g+F)
 assert abs(q-F)<d+1e-4
 ring=max(0,g+F-q,-q);washer=max(q,0);shoulder=max(q-g-F,0)
 rows.append(dict(tag=k[0],ix=k[1],mirror=k[2],name=name,ring=ring,washer=washer,shoulder=shoulder,bandtol=.030,ringP=4*ring/(pi*(6.98**2-6.825**2)-.20*.155),ringB=4*6*ring*3.47/(pi*13*1.36**2),washerB=4*6*washer*1.8/(pi*16.6*(.50 if name[0]=='L'else 1.03)**2)))
assert not stored
with open('ring8.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for group in ['LC','LD','RC','RD']:
 for key in ['ring','washer','shoulder','ringP','ringB','washerB']:
  print(group,key,max(x[key]for x in rows if x['name']==group))
