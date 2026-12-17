from math import pi,hypot,sqrt
import csv,hashlib
from pathlib import Path
def read(s):return list(csv.DictReader(open(s+'.csv',encoding='utf-8-sig')))
def save(s,w):
 with open(s+'.csv','w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=w[0]);wr.writeheader();wr.writerows(w)
K=float(read('kt')[-1]['vmK']);A=pi*(6.5**2-4**2);W=pi*(6.5**4-4**4)/26
v={};rows=[]
for r in read('../eyes7'):
 if r['tag'] not in ('both','mu05','round','round05'):continue
 face=r['motor'][0]+r['part'][0]
 key=tuple(r[j]for j in ['tag','pose','mirror','ix'])+(face,)
 if r['part'][1]=='2':
  v[key]=float(r['Fx']);continue
 Fx,Fy,Fz,Mx,My,Mz=[float(r[j]) for j in ('Fx','Fy','Fz','Mx','My','Mz')]
 f2=v.pop(key)
 F=max(abs(Fx),abs(Fx+f2));V=hypot(Fy,Fz)
 for s in ((80.75,81.97)if face[0]=='L'else(80.48,81.7)):
  M=hypot(My+(s-73)*Fz,Mz-(s-73)*Fy)
  vm=hypot(M/W+F/A,sqrt(3)*2*V/A)
  z=abs(Fx)+abs(f2)
  u=float(r['slide']);D=float(r['drag'])
  q0=Fx-(D if u>1e-8 else -D) if abs(u)>1e-8 else (0 if face[0]=='L' else Fx+f2)
  assert abs(q0-Fx)<=D+1e-5
  left=max(0,Fx+f2-q0);right=max(0,-q0);ring=max(left,right)
  rows.append(dict(tag=r['tag'],pose=r['pose'],mirror=r['mirror'],ix=r['ix'],fit=r['fit'],face=face,s=s,F2=f2,F3=Fx,M=M,V=V,nom=vm,vmBendingOnly=K*M/W,ringForce=ring,Ffront=left,Fback=right,probe=z,pressure4=4*z/(pi*(6.98**2-6.825**2)-.2*.155),strip4=4*6*z*3.07/(pi*13*1.2**2)))
assert not v
save('load',rows)
summary=[]
for y in read('../summary7'):
 if y['tag'] not in ('both','mu05','round','round05'):continue
 q=[r for r in rows if r['tag']==y['tag'] and r['pose']==y['pose']and r['mirror']==y['flip']]
 assert abs(max(r['nom'] for r in q)-float(y['groove']))<1e-7
 for g in ('C','D'):
  z=[r for r in q if r['face'][1]==g]
  m=max(z,key=lambda r:r['nom']);b=max(z,key=lambda r:r['vmBendingOnly']);w=max(z,key=lambda r:r['probe'])
  summary.append(dict(tag=y['tag'],pose=y['pose'],mirror=y['flip'],group=g,n=len(z)//2,nom=m['nom'],pos=m['face'],ix=m['ix'],B=b['vmBendingOnly'],Bi=b['ix'],Bs=b['s'],Bface=b['face'],ringN=max(r['ringForce']for r in z),peakProbe=w['probe'],probeI=w['ix'],p4=w['pressure4'],strip4=w['strip4']))
save('peaks',summary)
for k in ['both','mu05','round','round05']:
 for g in ('C','D'):
  s=[r for r in summary if r['tag']==k and r['group']==g]
  print(k,g,*[max(r[f] for r in s)for f in ['nom','B','ringN','peakProbe','p4','strip4']])
print(len(rows))

