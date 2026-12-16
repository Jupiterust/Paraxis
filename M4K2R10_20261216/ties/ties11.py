"""Offline K10 tie sensitivity, SI-derived N mm MPa. No robot modules."""
import csv, math, hashlib, itertools
from pathlib import Path
import numpy as np
from math import pi,sqrt
k=Path('E:/Paraxis/M4K2R9_20261216')
dest=Path(__file__).resolve().parent
digest=lambda f: hashlib.sha256(f.read_bytes()).hexdigest().upper()
assert digest(k/'SHA256.txt')=='294A1DC3B993ED4E397FD576630A6D13F6B7C3D65E78ABA2C788897F425A2FC1'
for l in (k/'SHA256.txt').read_text().splitlines():
 h,f=l.split('  ',1)
 assert h==digest(k/f),f
def read(f):
 return list(csv.DictReader((k/(f+'.csv')).read_text(encoding='utf-8-sig').splitlines()))
def save(f,rows):
 print(f,len(rows))
 with (dest/(f+'.csv')).open('w',encoding='utf-8-sig',newline='') as out:
  h=csv.DictWriter(out,fieldnames=list(rows[0]));h.writeheader();h.writerows(rows)
A=lambda d,h=0:pi*(d*d-h*h)/4
P=.5;E=210000;D=2.38;n=11
Ar=A(D);As=5.03;At=A(5,3)
W=pi*D**3/16
ref=read('refine')
assert len(ref)==30
F=max(float(r['bolt']) for r in ref)
stiff=max((r for r in read('stiff') if r['name']=='long'),key=lambda r:float(r['peak']))
assert abs(float(stiff['peak'])-F)<.001
U=max(float(r['bolt'])-float(r['P']) for r in ref)
u=float(stiff['rate'])
print('K10 refined peak, upper increment probe, rate',F,U,u)
def tooth(load,n,ktooth,gap):
 # complementary elastic energy plus geometric gap work under force control
 B=np.tri(n-1,n)
 g=np.linspace(0,gap*.001,n)
 H=np.eye(n)/ktooth+P/E*(1/Ar+1/At)*(B.T@B)
 t=g-P/E*load/Ar*B.sum(0)
 active=list(range(n))
 for j in range(n*n):
  K=len(active)
  C=np.ones((K+1,K+1));C[:-1,:-1]=H[np.ix_(active,active)];C[-1,-1]=0
  q=np.zeros(n);v=np.linalg.solve(C,np.r_[-t[active],load]);q[active]=v[:-1]
  if q.min()<-1e-8:
   active.remove(q.argmin());continue
  delta=H@q+t+v[-1]
  if delta.min()<-1e-12:
   active.append(int(delta.argmin()));continue
  assert abs(q.sum()-load)<1e-7 and max(abs(q*delta))<1e-8
  # replay displacement difference along rod + sleeve starting at tooth 1
  s=q.cumsum()[:-1]
  x0=q[0]/ktooth+g[0]-delta[0];x=np.r_[x0,x0+np.cumsum(P/E*(s/At-(load-s)/Ar))]
  assert max(abs(q-ktooth*np.maximum(x-g,0)))<1e-7
  return q
 raise ValueError
teeth=read('thread/teeth')
for a in teeth:
 if a['name']=='long':
  q=tooth(1,int(a['n']),float(a['k']),0)
  assert max(abs(q-np.fromstring(a['w'],sep=' ')))<1e-9
q=tooth(1,n,3e5,0);s=q.cumsum()[:-1]
c=(q@q)/3e5+P/E*np.sum((1-s)**2/Ar+s*s/At)+(27.75/A(3)+2.25/At)/E
assert abs(1/c-float(stiff['kb']))<1e-4
assert abs(1/(c+1/33672.2281145988)*.001-u)<1e-6
print('no gap',q[0],F/Ar,F/As,F*q[0]/(pi*D*.25))
pitch=[]
for F0,kt,g in itertools.product([1200,F],[30000,100000,300000],[-8,-4,-2,-1,0,1,2,4,8]):
 q=tooth(F0,n,kt,g)
 peak=max(q)
 pitch.append(dict(F=F0,k=kt,lead_um=g,contact=sum(q>1e-6),tooth=q.argmax()+1,peak=peak,share=peak/F0,rodShear=peak/(pi*D*.25),nutShear=peak/(pi*3*.25),bearing=peak/A(3,2.46),rodShearMean=F0/(n*pi*D*.25),nutShearMean=F0/(n*pi*3*.25),q=' '.join('%.9f'%x for x in q)))
 if kt==300000 and F0==F:print('pitch',g,pitch[-1]['contact'],pitch[-1]['tooth'],*(round(pitch[-1][x],4) for x in ('share','rodShear','nutShear','bearing')))
save('pitch',pitch)
# force plateau: full thread nominal and local co-stress screens; no notch or head credit
def limits(Y,proof,frac,lever,rem,dT,settle,slip_degrees,scatter):
 h=11e-3*35*dT
 low=(1200+u*(h+settle+P*1000*slip_degrees/360))/(1-scatter)
 add=u*h+U
 Yb=Y*frac
 sratio=tooth(1,n,300000,0)[0]
 bounds=dict(proof=(proof-add),shaftAssembly=Yb/sqrt((1/Ar)**2+3*(lever/W)**2),
  shaftHot=(sqrt((Yb/Ar)**2+3*(lever*rem/W)**2*(Yb**2-(add/Ar)**2))-add/Ar**2)/((1/Ar)**2+3*(lever*rem/W)**2),
  rodTooth=Yb*pi*D*.25/(sqrt(3)*sratio)-add,
  nutTooth=900*frac*pi*3*.25/(sqrt(3)*sratio)-add,
  nutTail=900*frac*At-add)
 a=(1+scatter)*low
 vm=lambda x,y:math.hypot(x/Ar,sqrt(3)*y/W)
 assert abs(vm(bounds['shaftHot']+add,bounds['shaftHot']*lever*rem)-Yb)<1e-6
 hi=min(bounds.values())/(1+scatter)
 return dict(Y=Y,frac=frac,lever=lever,rem=rem,dT=dT,settle=settle,play=slip_degrees,scatter=scatter,low=low,hi=hi,width=hi-low,control=min(bounds,key=bounds.get),init_hi=a,load_hi=a+add,assembly_VM=vm(a,a*lever),hot_VM=vm(a+add,a*lever*rem),**{k:v/(1+scatter) for k,v in bounds.items()})
rows=[limits(y,p,*params)for y,p in [(940,4180),(1100,4880)]for params in itertools.product([.8,1],[.2,.4],[0,.5,1],[20,30,45],[5,10,20],[0,1,3,6],[.05,.1,.15])]
save('window',rows)
for row in rows:
 if row['frac']==.8 and row['dT']==30 and row['settle']==10 and row['scatter']==.05 and not row['play']:
  print('window',row['Y'],row['lever'],row['rem'],row['control'],*[round(row[q],2)for q in ('low','hi','width','assembly_VM','hot_VM')])
T=[]
for P0,dt,z,a in itertools.product([1704.4055571851243,1750,1800,1850,1900],[30,45],[5,10,20],[.05,.10]):
 margin=((1-a)*P0-1200)/u-.011*35*dt-z
 b=(1+a)*P0+u*.011*35*dt+U
 T.append(dict(P0=P0,dT=dt,settle=z,scatter=a,slack_um=margin,slack_deg=margin*360/(P*1000),Fhi=b,VM04hot=math.hypot(b/Ar,sqrt(3)*P0*(1+a)*.4/W)))
 if z==10 and dt==30 and a==.05:print('slack',T[-1])
save('retention',T)
print('OK')

# K10 alternative response plots as numerical table, not a drawing tolerance.
limits2=[]
for t in T:
 if t['dT']!=30 or t['settle']!=10 or t['scatter']!=.05: continue
 for a in [-4,0,1,2,3,4,8]:
  q=tooth(t['Fhi'],n,300000,a)
  pitchF=max(q)
  rod=pitchF/(pi*D*.25);nut=pitchF/(pi*3*.25)
  limits2.append(dict(P0=t['P0'],play=t['slack_deg'],Fhi=t['Fhi'],lead_um=a,peak=pitchF,rodShear=rod,nutShear=nut,rodMinWidth=pitchF*sqrt(3)/(pi*D*.8*940),nutMinWidth=pitchF*sqrt(3)/(pi*3*.8*900),vmSimultaneous=math.hypot(t['VM04hot'],sqrt(3)*rod),active=sum(q>1e-6)))
  if t['P0']==1800:print('shift',*[round(x,4)for x in limits2[-1].values()])
save('work',limits2)
print('loads OK')
