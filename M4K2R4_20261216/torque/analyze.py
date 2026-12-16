from pathlib import Path
import hashlib, csv, json, math
from itertools import product
import numpy as np
from math import pi
d=Path(__file__).resolve().parent
root=Path('E:/Paraxis');p=root/'M4K2R3_20261216';q=root/'M4K2R2_20261216';m=Path('D:/桌面/摆线关节电机——开源文件1')
src={}
def read(f,h=''):
 b=f.read_bytes();v=hashlib.sha256(b).hexdigest().upper();src[str(f)]=v
 if h:assert v==h
 return b.decode('utf-8-sig') if f.suffix in ['.csv','.txt'] else b
def tab(b):return list(csv.DictReader(b.splitlines()))
def index(path,h):
 return {y:x for x,y in [s.split('  ',1) for s in read(path/'SHA256.txt',h).splitlines()]}
def save(n,rows):
 with (d/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
a=index(p,'A9FAB6E9FC609E94A092D995DB6CCDF12FE2F28A6488C59156ED8D736C35179A');b=index(q,'462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
for n in ['common4.py','dogs4.py','interface.py','checkjoint.py','REPORT.md']:read(p/n,a[n])
for n in ['关节电机-BOM.xlsx','关节电机-结构设计报告.pptx','cnc/关节电机-动力输出法兰盘.STEP']:read(m/n)
rows=tab(read(q/'flange.csv',b['flange.csv']));old=tab(read(p/'clamp.csv',a['clamp.csv']))[1::2];assert len(rows)==len(old)==1408
(d/'source.json').write_text(json.dumps(src,ensure_ascii=False,indent=1),encoding='utf8')
F=np.array([[float(r['F'+k]) for k in 'xyz']for r in rows]);M=np.array([[float(r['M'+k])*1000 for k in 'xyz']for r in rows])
N=abs(F[:,1]);V=np.linalg.norm(F[:,::2],axis=1);B=np.linalg.norm(M[:,::2],axis=1);T=abs(M[:,1])
gr=np.array([r['group'] for r in old]);cases=['foot','Q1','450','challenge']
for r,v in zip(rows,old):assert [r[k] for k in ('i','j','k','share')]==[v[k] for k in ('id','j','k','share')]
base=[dict(n=i,i=r['i'],j=r['j'],k=r['k'],share=r['share'],group=gr[i]) for i,r in enumerate(rows)]
R=18.25;D=3.5;w=1.78;g=.030;L=2
def face(t):
 # total removed obround = two translated semicircles and 2w x 2t belt
 A=pi*(22**2-10.3**2-6*2.15**2)-3*(pi*w*w+4*w*t)
 J=pi*((22**4-10.3**4)/2-6*(2.15**4/2+16**2*2.15**2))
 J-=3*((pi*w*w+4*w*t)*R**2+pi*w**4/2+pi*w*w*t*t+8*t*w**3/3+4*w*t*(w*w+t*t)/3)
 seal=(N+B*44*A/J)/6
 return A,J,seal,seal+(V+T*22*A/J)/(6*.18)
A,J,u,v=face(0)
assert max(abs(v-np.array([float(r['friction18'])for r in old])))<1e-8
print('face',A,J);A,J,seal,req=face(.3);print('slot',A,J)
for i in range(1408):
 base[i].update(plain=u[i],stick18=v[i],slotted=seal[i],slotstick18=req[i])
save('clamp',base)
def show(name,x):
 print(name,*[round(float(max(x[gr==k])),5) for k in cases])
show('seat',seal);show('req18',req)
# pressure scatter by retained preload plane first harmonic; worst bolt sign chosen for each rim location
# transfer ratio to worst local equivalent pressure loss per relative tolerance
c=32*22*A/J;loss=max(np.mean(np.abs(1+c*np.cos(t+np.arange(6)*pi/3)))for t in np.linspace(0,pi/3,1001))
print('loss',loss,c)
# planar angular dependence: mean abs convex cos restricted opposite pairs => sum max(1,c|cos|)/3; derivative branch extremes
loss=max(2*c,1+3**.5*c,2+c,3)/3;print('lossbound',loss)
table=[]
for P,s,eta,mu in product([1600,2000],[0,.05,.1],[.75,.85],[.12,.18,.25]):
 low=P*eta*(1-s*loss);upper=P*(1+s)
 sn=seal+(req-seal)*.18/mu
 for group in cases:
  ix=gr==group
  table.append(dict(group=group,P=P,scatter=s,eta=eta,mu=mu,net=low,required=max(sn[ix]),short=sum(sn[ix]>low),opens=sum(seal[ix]>=low),max_start=upper))
save('loss',table)
# translation constrained in-plane, tangential-only, all torque transferred. Exact active set via sorted gaps
ang=np.radians([18,138,258]);U=np.column_stack((np.sin(ang),-np.cos(ang)))
def bend(f):return f*32/(pi*D**3)
pv=[];fr=[];maps=[]
for K in [20000,80000,200000]:
 for tol in [0,.002,.005,.01,.02]:
  h=np.array(list(product([-tol,tol],repeat=3))) if tol else np.zeros((1,3))
  gaps=np.sort(g+h,axis=1)
  demand=T/R
  y=np.min((np.cumsum(gaps,axis=1)[None,:,:]+demand[:,None,None]/K)/np.arange(1,4),axis=2)
  f=K*np.maximum(0,y[:,:,None]-(g+h)[None,:,:])
  signed=f*np.sign(M[:,1,None,None])
  assert np.max(abs(np.sum(f,axis=2)-demand[:,None]))<1.e-7
  res=np.linalg.norm(F[:,None,::2]-signed@U,axis=2)
  for group in cases:
   ix=gr==group
   peak=np.max(f[ix]);worst=np.max(demand[ix])
   pv.append(dict(K=K,tol=tol,group=group,peak=peak,fraction_at_peak=peak/worst,p=peak/(D*L),bend=bend(peak),residual=max(res[ix].ravel()),V=K*tol,all3_T=4*tol*K*R/1000))
  if K==80000 and tol==.005:
   for i in range(len(T)):
    m0=np.argmax(f[i].max(axis=1))
    maps.append(dict(n=i,f1=f[i,m0,0],f2=f[i,m0,1],f3=f[i,m0,2],active=np.sum(f[i,m0]>1.e-5),slip=y[i,m0],maxRes=np.max(res[i])))
 # free, 3 slot statically determinate, ignores axial thrust transferred by bolts; all transverse+torque by lugs
 z=M[:,1,None]/(3*R)+2/3*F[:,::2]@U.T
 assert np.max(abs(z@U-F[:,::2]))<1.e-7 and np.max(abs(R*np.sum(z,axis=1)-M[:,1]))<1.e-6
 d0=np.sign(z)*g+z/K
 offset=(2/3)*d0@U;theta=np.mean(d0,axis=1)/R
 assert np.max(abs(d0-(offset@U.T+R*theta[:,None])))<1.e-7
 if K==80000:
  for i,r in enumerate(base):
   fr.append(dict(n=i,F1=z[i,0],F2=z[i,1],F3=z[i,2],shift=np.linalg.norm(offset[i]),theta=np.degrees(theta[i]),peak=max(abs(z[i])),p=max(abs(z[i]))/(D*L),bend=bend(max(abs(z[i])))))
  for k in ('peak','p','bend','shift','theta'):show(k,np.array([abs(r[k]) for r in fr]))
save('centered',pv);save('peaks',maps);save('floating',fr)
for v in pv:
 if v['K']==80000 and v['group'] in ['foot','challenge']:print(*[round(float(v[k]),4) for k in ['tol','peak','fraction_at_peak','p','bend','residual','all3_T']])
for mm in [10,11,12]:
 print('length',mm,'net',mm-.1-7.6-1,'bottom',4.9-(mm+.1-7.4))
# local line-contact proxy with two aluminium half spaces; explicit modulus is a scenario
E=69000/(2*(1-.33**2))
forces=np.array([r['peak']for r in fr]);peak=np.sqrt(forces*E/(L*pi*(D/2)))
show('line',peak);show('halfwidth',2*forces/(L*pi*peak))
# tangential slots and free translation capacities
# plus 3.5 mm fitted flats alternate; 1D average req width vs allowable pressure, not an assertion on material
for pr in [80,150,200]:show('width'+str(pr),forces/(L*pr))
# compare clearance and thread stripping demand with trial dimensions
bolts=tab(read(p/'interface.csv',a['interface.csv']))
tabt=[]
for mm in [10,11,12]:
 for g0 in cases:
  ext=max(float(r['absN']) for r in bolts if r['load']==g0)
  for init in [1600,2000]:
   f=init*1.05+ext;net=mm-.1-7.6-1
   tabt.append(dict(length=mm,group=g0,init=init,peak=f,L_eff=net,bottom=4.9-(mm+.1-7.4),shear=f/(.5*pi*3.5*net),root=f/(pi*3.1**2/4),bearing=f/(pi*(7.5**2-4.3**2)/4)))
save('threads',tabt)
(d/'source.json').write_text(json.dumps(src,ensure_ascii=False,indent=1),encoding='utf8')
# twin flats trial, R1.75, half thickness 1.20, boss loaded tangentially, retaining radial central 2.4 mm face only
a=D/2;h=1.2;theta0=np.arcsin(h/a)
width=2*np.sqrt(a*a-h*h);area=2*(h*np.sqrt(a*a-h*h)+a*a*theta0)
I=a**4*(theta0/2-np.sin(4*theta0)/8)
print('flat',width,area,I,I/h)
show('flat_face2.4',forces/(2.4*L));show('flat_face2.5',forces/(2.5*L));show('flat_bend',forces*L*h/(2*I))
print('kinematic',max(r['shift'] for r in fr),max(abs(r['theta'])for r in fr),.15-.05-max(r['shift']for r in fr)-16*np.radians(max(abs(r['theta'])for r in fr)))
extra=[]
for r in tabt:
 if r['length']!=10:continue
 q=r.copy()
 q.update(L_eff=2.3,bottom=1.2,shear=r['peak']/(.5*pi*3.5*2.3))
 extra.append(q)
 if r['init']==2000:print('full',q)
save('full10',extra)
keys=[]
for v in pv:
 for pr in [80,150,200]:
  f=v['peak'];keys.append(dict(K=v['K'],tol=v['tol'],group=v['group'],peak=f,pressure_assumed=pr,width_needed=f/(L*pr),face2p4=f/(L*2.4),root=f*L*h/(2*I)))
save('flat',keys)
