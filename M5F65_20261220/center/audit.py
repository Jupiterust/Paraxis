from predict import *
from collections import Counter
import hashlib,json
def audit(n):
 label=f'V{n}';z=np.load(f'{label}_input.npz')
 Y=flat(z)
 ids=sorted(int(p.stem)for p in Path(label).glob('*.npz'))
 material=[];checks=[]
 fields=('center','R','q','tau')
 v=read(label,ids)
 cal=read('QS',ids)
 for i,j in enumerate(ids):
  F,T,r=measure(label,j)
  r.update(ratio=n,inputDF=peak(F-Y[j,:135].reshape(45,3).sum(0)),inputDH=peak(T-Y[j,270:]),dTau=peak(v['tau'][i]-cal['tau'][i]),dCenter=peak(v['center'][i]-cal['center'][i]),staticTau=peak(cal['tau'][i]),actualTau=peak(v['tau'][i]))
  material.append(r)
  if i and i<len(ids)-1 and ids[i-1]+1==j==ids[i+1]-1:
   sl=slice(i-1,i+2)
   y=ret(v['center'][sl],v['R'][sl],n)[1]
   df=peak(F-y[:135].reshape(45,3).sum(0));dh=peak(T-y[270:])
   g=margin(v['q'][sl],v['tau'][i:i+1],n)[0]
   row=dict(**r,df=df,dh=dh,ok=int(df<=1e-4 and dh<.01),gF=peak(y[:135]-Y[j,:135]),gB=peak(y[135:270]-Y[j,135:270]),margin=min(g),axis=axes[np.argmin(g)],hip=min(g[cols]),ank=min(g[ank]))
   row.update(dict(zip(axes,g)));checks.append(row)
 save(f'actual{n}.csv',material);save(f'recheck{n}.csv',checks)
 print(n,len(material),len(checks),'good',sum(q['ok']for q in checks),'failed',[q['tick']for q in checks if not q['ok']])
 for arr,keys in [(material,'pk mu deg inputDF inputDH dTau dCenter wheel w1 w03'),(checks,'df dh gF gB margin hip ank')]:
  for k in keys.split():
   q=(min if k in ('margin','hip','ank','wheel','w03')else max)(arr,key=lambda q:q[k]);print(k,q['tick'],q[k])
 return len(material),len(checks),sum(q['ok']for q in checks)
def loadcsv(p):
 with Path(p).open(encoding='utf-8-sig')as f:return list(csv.reader(f))
def count():
 paths=set()
 for f in Path().glob('reads*.json'):paths.update(map(Path,json.loads(f.read_text('utf-8-sig'))))
 for fold,names in [('M5F60_20261220','smooth/env.ps1 land/landmodel.py center/landmodel.py center/map.csv smooth/transit60.py center/tanland.py'),('M5F61_20261220','mid/reload.py mid/area.npy mid/slow.py'),('M5F63_20261220','dyn/run63.py REPORT.md'),('M5F64_20261220','physics.py lift/elastic64.py lift/REPORT.md lift/meter64.py lift/audit.py lift/contact.py lift/paired.csv lift/checks.csv check64.py REPORT.md REPRO.md'),('M5F39_20261219','tensor.npz'),('M5F38_20261219','mass/coeff.npz')]:
  paths.update(root/fold/q for q in names.split())
 paths.update((root/'M5F60_20261220/center').glob('tangent*.npy'))
 f=root/'M5F59_20261220/env.ps1'
 while f.is_file():
  paths.add(f)
  import re
  m=re.search(r'E:/Paraxis/(M5F\d+_\d+)',f.read_text('utf-8-sig'))
  if not m:break
  f=root/m.group(1)/'env.ps1'
  if f in paths:break
 records=[dict(path=p.relative_to(root).as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(paths)if p.is_file() and p.suffix!='.pyc']
 save('inputs.csv',records)
 calls=sum([loadcsv(p)for p in Path().glob('calls*.csv')],[])
 poses=loadcsv('poses.csv')
 assert Counter(map(tuple,poses))==Counter(tuple(v[:2])for v in calls)
 print('inputs',len(records),'calls',len(calls))
 return dict(group='center',calls=len(calls),steps=sum(int(v[2])for v in calls),fail=sum(int(v[4])for v in calls),explicit=len(poses),logged=len(poses),static=len(rows('static.csv')),inertia=len(rows('inertia.csv')),lp=0,robot=0,CAD=0)
if __name__=='__main__':
 for k in 'df dh deg pk min17 min19 w03 w1 wheel'.split():
  q=(min if k in ('min17','min19','w03','wheel')else max)(rows('static.csv'),key=lambda q:float(q[k]))
  print(k,q['tick'],q[k])
 a=audit(17);b=audit(19)
 m=count()
 m.update(v17=a[0],v19=b[0],rate17=a[1],rate19=b[1],pass17=a[2],pass19=b[2])
 assert m['static']+m['v17']+m['v19']+m['fail']==m['calls']
 save('meter.csv',[m]);print(m)

