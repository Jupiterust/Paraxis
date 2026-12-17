from math import pi,sqrt,hypot
from pathlib import Path
import csv,hashlib,itertools
import numpy as np
p=Path('E:/Paraxis/M4LR10_20261217')
def write(n,rows):
 with open(n+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
sha={r.split('  ',1)[-1]:r.split('  ')[0]for r in (p/'SHA256.txt').read_text().splitlines()}
def read(n):
 assert hashlib.sha256((p/n).read_bytes()).hexdigest().upper()==sha[n]
 with (p/n).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
e=sorted(read('eyes10.csv'),key=lambda q:q['tag']);r=read('hub/ring10.csv')
variants=[('J11',2.82,1.68),('J11S',1.68,.50),('noSlot',1.20,0)]
bounds=[]
for (ver,L,d),(mode,u,v,spacing,c,theta) in itertools.product(variants,[('nom',.05,.58,1.37,.0,0.),('trial',.055,.60,1.36,.015,.004),('over',.07616,.60616,1.35,.03,.008)]):
 # worst-case independent upper and lower single-side gaps and min ring thickness. Include step placement uncertainty in L/d.
 for s in 'LR':
  g3=v if s=='L'else u
  t=8.37*theta+c
  overlap=min(spacing,L-2*g3-t-.025)
  stop=spacing+d-L-2*c-8.37*theta
  bounds.append(dict(name=ver,mode=mode,side=s,axialRing=overlap,through=L-(2+u+v)-t,tip=stop,radialStep=.14-2*c-2*.025-L*theta,ringOffset=.08-2*c-.025-L*theta))
write('fit11',bounds)
print(*bounds[2:4],*bounds[8:10],sep='\n')
rows=[];results=[]
for i,g in enumerate(r):
 x=e[2*i];assert g['tag']==x['tag'] and g['ix']==x['ix']and x['part'][1]=='2'and g['mirror']==x['mirror']
 tag=g['tag']; F=np.array([float(x['Fy']),float(x['Fz'])]);D=np.array([float(x['Mz']),-float(x['My'])])
 if tag=='RE' or tag.startswith('edge'):
  left,right=[2,2]if tag=='RE' else [int(n)for n in tag[-2:]]
  T=(D+(7-left/3)*F)/(14-(left+right)/3)
  peak=2*np.linalg.norm(F-T)/left/14
  assert abs(max(peak,2*np.linalg.norm(T)/right/14)-float(x['projected']))<1e-6
 else:
  p0=(F/14-D*6/14**2)/14;p1=D*12/14**4
  peak=np.linalg.norm(p0)
  assert abs(max(peak,np.linalg.norm(p0+14*p1))-float(x['projected']))<1e-6
 out=dict(tag=tag,ix=g['ix'],mirror=g['mirror'],name=g['name'],pEnd=peak)
 for ver,L,d in variants[:2]:
  if tag=='RE' or tag.startswith('edge'):
   m=min(d,left)
   M=peak*(d*m-.5*(1+d/left)*m*m+m**3/(3*left))
   Q=peak*(m-m*m/(2*left))
  else:
   M=np.linalg.norm(p0*d*d/2+p1*d**3/6);Q=np.linalg.norm(p0*d+p1*d*d/2)
  out[ver]=6*M/.75**2
  out[ver+'V']=1.5*Q/.75
  out[ver+'comb']=hypot(out[ver],sqrt(3)*out[ver+'V'])
 ring=float(g['ring']);out.update(ring=ring,ringP=4*ring/(pi*(6.98**2-6.875**2)-.20*.105),ringB=24*ring*1.30/(pi*13*1.36**2),face=4*ring/(pi*(7.68**2-7.05**2)-.20*.63))
 rows.append(out)
write('loads11',rows)
for tag in ('RN','RS','RF','RE','allR'):
 t=[a for a in rows if a['tag']==tag or tag=='allR'and not a['tag'].startswith(('P','Q'))]
 for k in ['pEnd','J11','J11S','J11comb','J11Scomb','ring','ringP','ringB','face']:
  q=max(t,key=lambda a:a[k]);results.append(dict(group=tag,item=k,tag=q['tag'],ix=q['ix'],mirror=q['mirror'],name=q['name'],peak=q[k]))
 print(tag,*(round(a['peak'],3)for a in results[-9:]))
write('max11',results)
rows=[]
for (ver,L,d),P,b in itertools.product(variants[:2],[1.,5.,10.,20.],[.5,1.,2.,4.]):
 m=L if ver=='J11S' else 2.7
 rows.append(dict(name=ver,P=P,b=b,arm=m,bend=6*P*m/(b*.46**2),deflection=4*P*m**3/(210000*b*.46**3)))
write('side11',rows)


