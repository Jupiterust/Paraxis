import csv,math,numpy as np
from pathlib import Path
from math import pi,sqrt
def table(n,r):
 with open(n+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def read(n):return list(csv.DictReader(Path(n+'.csv').read_text(encoding='utf-8-sig').splitlines()))
A=lambda d,h=0:pi*(d*d-h*h)/4
rootD=2.38
E=210000;P=.5
def dist(m,tail,k):
 # two axial rail segments and discrete flank springs; units N, mm
 L=np.zeros((2*m,2*m))
 for n,off in [(A(rootD),0),(A(tail,3),m)]:
  D=np.diff(np.eye(m),axis=0)
  L[off:m+off,off:m+off]+=D.T@D*E*n/P
 W=np.c_[-np.eye(m),np.eye(m)]
 L+=W.T@W*k
 f=np.zeros(2*m);f[0]=-1;f[-1]=1
 y=np.r_[0,np.linalg.solve(L[1:,1:],f[1:])]
 q=k*W@y
 assert max(abs(L@y-f))<1.e-10 and min(q)>0 and abs(sum(q)-1)<1.e-10
 # verify adjacent differences via remaining rail loads
 s=q.cumsum()[:-1]
 assert max(abs(np.diff(q)/k-P/E*(s/A(tail,3)-(1-s)/A(rootD))))<1.e-12
 return q
H=read('upper')
fit=[];sh=[];loads=[]
km=33672.2281145988;kb=30000;dh=kb*km/(kb+km)*.001
for label,p,low in [('residual',1200,0),('loss15',1200/.8075*1.05,1200/.8075),('hot',(1200+dh*21.55)/.95*1.05+dh*11.55,(1200+dh*21.55)/.95)]:
 cases=[r for r in H if abs(float(r['P'])-p)<1e-4]
 assert len(cases)==15
 B=max(float(r['bolt']) for r in cases);ph=max(float(r['pmax']) for r in cases)
 print(label,low,p,B,ph)
 for name,tail,L,blind in [('base',4.6,6,1.5),('long',5,7.5,None)]:
  row=dict(mode=label,name=name,target=low,hi=p,tension=B,edge=ph,front=B/A(7.36,5.8),back=B/A(5.6,3.4),tail=B/A(tail,3),rod=B/A(3),root=B/A(rootD),headPunch=B/(pi*3*2.25),capPunch=B/(pi*5.68*2.0),headLever=(B/A(5.6,3.4))*3*((2.8-1.5)**2-(1.7-1.5)**2)/2.25**2,capLever=(B/A(7.36,5.8))*3*((3.68-2.84)**2-(2.9-2.84)**2)/2**2)
  loads.append(row)
  if label=='hot':print(row)
  for scenario,tip,mouth,loss,run in [('base',.5,.5,0,1.),('harsh',.75,.75,.25,2.),('margin',.75,.75,.25,2.5)]:
   end=L-tip
   if blind is not None:end=min(end,L+blind-run)
   length=end-mouth-loss
   n=math.floor(length/P)
   for k in [3e4,1e5,3e5]:
    w=dist(n,tail,k)
    F=B*max(w);po=F*math.tan(pi/6)/(pi*3*P)
    a=dict(mode=label,name=name,trial=scenario,n=n,L=length,k=k,first=w[0],last=w[-1],maxLoad=F,bearing=F/A(3,2.46),boltShear=F/(pi*rootD*.5*P),sleeveShear=F/(pi*3*.5*P),avgBoltShear=B/(pi*rootD*.5*P*n),hoop=po*(tail**2+3**2)/(tail**2-3**2),w=' '.join('%.10f'%q for q in w))
    fit.append(a)
    if k==1e5 and label=='hot':print(name,scenario,n,*[round(a[u],3)for u in ['first','maxLoad','boltShear','sleeveShear','hoop']])
  if low:
   for rad in [.0,.2,.4]:
    F=low*1.05
    T=rad*F
    tau=16*T/(pi*rootD**3)
    sh.append(dict(mode=label,name=name,rad=rad,F=F,T=T,root=F/A(rootD),tau=tau,VM=sqrt((F/A(rootD))**2+3*tau**2),pinPair=T/(2*(2.58 if name=='long' else 2.3)),pinSingle=T/(2.58 if name=='long' else 2.3)))
table('load',loads);table('teeth',fit);table('twist',sh)

