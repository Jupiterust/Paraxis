from src import *
from math import pi
def read(path):return list(csv.DictReader(open(path,encoding='utf-8-sig')))
profiles=read('bridge_pose.csv')
cross=[]
for name,t in scenes.items():
 for side in 'LR':
  o,r,th=frame(t,side);a=np.array([1.,0.,0.]);d=np.array([np.cos(th),np.sin(th),0])
  k=(a-d)/np.linalg.norm(a-d)
  lower={'C':64*a@k-12,'D':-64*d@k-12}
  for p in profiles:
   if p['scene']!=name or p['side']!=side:continue
   j=p['arm'];x,y,z=map(float,[p['x'],p['y'],p['z']])
   u=a if j=='C' else d
   n=k if j=='C' else -k
   q=(k if j=='C' else -k)@np.cross([0,0,1],u)
   lower[j]=min(lower[j],x*(n@u)+y*q-9,float(p['s'])*(n@u)+11*y*q/24-9)
  cross.append(dict(name=name,side=side,angle=np.degrees(th),support_only=128*np.sin(th/2)-24,bridge=lower['C']+lower['D']))
save('cross.csv',cross);print(min(cross,key=lambda r:r['bridge']))
# independent force translation in CPE coordinates on all wide rows
a=200.5495503844436;L=418.5042041589329
source=[r for r in read(e/'M4J2_20261216/balance/share.csv') if r['scenario']=='ref']
w=read('wide.csv');c=read('reactions.csv');rows=[]
for i,r in enumerate(w):
 x=source[i//2];y=lambda k:float(r[k])
 d=np.r_[float(x['de']),float(x['dt']),0];n=np.array([0.,0.,1.]);b=np.cross(n,d)
 p=np.r_[a,0.,0.];D=p-L*d;O=381.29542519976*np.r_[y('Cr'),y('Cs'),0.]
 for j,pos,F,K in [('C',np.zeros(3),np.r_[float(x['Ce']),float(x['Ct']),y('Cn')],np.r_[y('Kce'),y('Kct'),0]),('D',D,d*float(x['Dax'])-b*float(x['Ptrans'])+n*y('Dn'),1000*(d*y('T')+b*y('Bd')))]:
  axis=(O-pos)/np.linalg.norm(O-pos);trans=np.cross(n,axis)
  u,=[v for v in c if int(v['id'])==i and v['arm']==j and v['D']=='14' and v['d']=='8']
  A=float(u['axial']);f=F-axis*A;M=K.copy()
  for h,t in [('R1',69),('R2',93)]:
   g=trans*float(u[h+'j'])+n*float(u[h+'n']);M-=np.cross(O-axis*t-pos,g);f-=g
  rows.append(dict(id=i,ray=j,N=np.linalg.norm(f),Nmm=np.linalg.norm(M),free=abs(axis@K)))
save('closure.csv',rows)
for j in ['N','Nmm','free']:
 err=max(r[j] for r in rows);print(j,err);assert err<1e-6
refs=[e/'M4J2R2_20261216'/x for x in ['upstream/stiffness.csv','insert/dogs.csv']]+[e/'M4J2_20261216/balance/share.csv',old/'inputs.json',old/'poses.csv',r3/'SHA256.txt']
for p in refs[:-1]:
 tab=(p.parent.parent/'SHA256.txt').read_text(encoding='utf-8-sig')
 assert sha(p)+'  '+p.relative_to(p.parent.parent).as_posix() in tab
save('sources.csv',[dict(path=p.relative_to(e).as_posix(),bytes=p.stat().st_size,hash=sha(p)) for p in refs])
