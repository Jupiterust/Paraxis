import csv,json,math,numpy as np
from pathlib import Path
m=Path('E:/Paraxis/M4K2_20261216')
rd=lambda f:list(csv.DictReader(f.open(encoding='utf-8-sig')))
import hashlib
for d,k in [(m,'final.json'),(m,'final.csv'),(m.parent/'M4K_20261216','shaft/affine.csv')]:
 assert hashlib.sha256((d/k).read_bytes()).hexdigest().upper()==next(l.split('  ')[0]for l in (d/'SHA256.txt').read_text().splitlines()if l.endswith('  '+k))
cases=rd(m/'final.csv');rows=json.loads((m/'final.json').read_bytes())
a=rd(m.parent/'M4K_20261216/shaft/affine.csv')
p=math.pi;out=[]
for i,row in enumerate(rows):
 c=cases[i//2];k=a[i//4*2+i%2];j=row['j']
 assert k['arm']==j and c['case']==k['case'] and c['side']==k['side']
 s=np.array(row['s']);v=np.array(row['R']);f=abs(float(k['axial']))
 assert np.linalg.norm(v.sum(0)-[-float(k['tangent']),float(c[j+'n'])])<1e-6
 def check(x,d):
  force=v[s<x].sum(0);M=np.linalg.norm(np.maximum(x-s,0)@v)
  A=p*(d*d-64)/4;W=p*(d**4-4096)/(32*d)
  bend=M/W+f/A;tau=2*np.linalg.norm(force)/A
  return math.hypot(bend,3**.5*tau)
 g0=max(check(x,14)for x in [80.75,81.97])
 g1=max(check(x,13)for x in [80.75,81.97])
 g2=max(check(x,13)for x in [80.48,81.70]);head=check(96.05,14);head2=check(96.30,14)
 out.append(dict(i=i//2,j=j,side=c['side'],case=c['case'],fit=c['fit'],ax=f,sum2=np.linalg.norm(v[s>81],axis=1).sum(),sum3=np.linalg.norm(v[s<81],axis=1).sum(),grooveR=g2,shoulderR=head2,R3=np.linalg.norm(v[s<81].sum(0)),groove_full=g0,groove=g1,shoulder=head))
with open('stress.csv','w',encoding='utf-8-sig',newline='')as file:
 w=csv.DictWriter(file,fieldnames=out[0]);w.writeheader();w.writerows(out)
for j in 'CD':
 for io in [0,1]:
  arr=[q for q in out if q['j']==j and int(q['i']>=96)==io]
  print(j,io,len(arr),*[round(max(q[k]for q in arr),4) for k in ['ax','groove_full','groove','shoulder','R3','grooveR','shoulderR','sum2','sum3']])
print(max(out,key=lambda x:x['groove']))
for f in [104,150]:
 print('b3 locator option shoulder and washer',6*f*3/(14*p*1.7**2),6*f*2.95/(14.1*p*1.05**2))
 # thrust from eye on 9.0..9.6, effective groove radius 6.53..7.0
 print(f,'ring lip p / groove p, half bending, shoulder, washer, flare, cup push stress probe')
 print(f/(p*(9.6**2-9**2)-.2*.6),f/(p*(7**2-6.53**2)-.2*.47),6*f*(9.6-6.53)/(2*p*6.53*1.2**2),6*f*3/(14*p*1.95**2),6*f*2.95/(14.1*p*.8**2),6*f*1.2/(14*p*.9**2),6*f*(10.3-9.6)/(2*p*9.6*.45**2))
# axial budgets, model-specific and no claim of achievable manufacturing
for dt in [0,40,80]:
 e=14*11e-6*dt
 print(dt,'K','b2',.05-.02-e,.05+.02+e,'b3',.30-.04-e,.30+.04+e,'cup',(1.1-.04)-(.60+.08+e+.04),'sleeve tilt limit mrad',1000*(.05-.02-e)/10)

