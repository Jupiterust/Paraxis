from pathlib import Path
import math,csv,hashlib,json
import numpy as np
from math import pi,sqrt,hypot
k=Path('E:/Paraxis/M4K2R10_20261216')
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest().upper()
assert sha(k/'SHA256.txt')=='0845992C838ABE9560D2FFC8427A37A7D119ABD64A7182DF84673DF45D391FD9'
for r in (k/'SHA256.txt').read_text().splitlines():
 h,f=r.split('  ',1);assert sha(k/f)==h
def read(f):return list(csv.DictReader((k/f).read_text(encoding='utf-8-sig').splitlines()))
def out(f,a):
 with Path(f+'.csv').open('w',encoding='utf-8-sig',newline='') as file:
  v=csv.DictWriter(file,fieldnames=list(a[0]));v.writeheader();v.writerows(a)
 print(f,len(a))
mix=json.loads((k/'mix.json').read_bytes())
U=max(max(np.subtract(v['bolt'],v['P']))for v in mix)
u=19.451753100968347
A=pi*2.38**2/4;B=4*pi;W=pi*2.38**3/16
n=11;K=300.;d=500/210000
c=d*(1/A+1/B)
I=np.eye(n);D=np.diff(I,axis=0);L=D.T@D
J=L+c*K*I
M=np.linalg.inv(J);f=d*(I[0]/A+I[-1]/B)
a=K*M@f;T=K*(c*K*M-I)
w=T@np.linspace(0,1,n);b=np.abs(T[:,1:-1]).sum(1)
print('increments',U,'lead/profile derivatives',a[0],w[0],b[0])
assert min(a)>0 and abs(a.sum()-1)<1e-12
out('influence',[dict(j=i+1,qF=a[i],qG=w[i],qR=b[i],qD=K,profile=' '.join(map(str,T[i,1:-1])))for i in range(n)])
def cap(Y):return .8*pi*.25*min(2.38*Y,3*900)/sqrt(3)
def screen(Y,ang,G,R=0,Z=0,dt=30,settl=10,sym=True):
 H=.385*dt;add=U+u*H;P=1200+u*(H+settl+500*ang/360)
 x=1/A**2+3*(.4/W)**2;y=add/A**2
 shaft=(sqrt(y*y+x*((.8*Y)**2-(add/A)**2))-y)/x
 gap=(np.abs(w)*G if sym else w*G)+b*R+Z*K
 hi=(cap(Y)-gap)/a-add
 j=hi.argmin()
 upper=min(shaft,hi[j])
 return dict(Y=Y,angle=ang,G=G,R=R,Z=Z,dt=dt,z=settl,L=P,H=upper,shaft=shaft,thread=hi[j],tooth=j+1,cap=cap(Y),mid=(P+upper)/2,half=(upper-P)/2,sc=(upper-P)/(upper+P),sc20=(upper-P-40)/(upper+P),extra=gap[j])
for t in read('window11.csv'):
 r=screen(float(t['Y']),float(t['angle']),float(t['lead']),sym=False)
 e=float(t['sc'])
 for col,field in [('L','lo'),('H','upper')]:assert abs(r[col]/(1-e if col=='L' else 1+e)-float(t[field]))<1e-6
print('windows 72 OK')
ang=4.9496235900093195
rows=[]
for Y in (940,1100):
 for theta in [0,1,ang/2,ang]:
  for G,R,Z in [(0,0,0),(2,0,0),(4,0,0),(2,.1,.1),(2,.2,.2),(2,.3,.3)]:
   q=screen(Y,theta,G,R,Z);rows.append(q)
   if theta in (0,ang):print(Y,round(theta,2),G,R,*[round(q[f],3) for f in ('L','H','half','sc','sc20')])
out('bounds',rows)
def verify(F,g,z):
 d0=np.linalg.solve(J,f*F+c*K*g);v=d0.copy()
 for k in range(30):
  mask=(v>g-z)*.5+(v>g+z)*.5
  t=((v>g-z)*(g-z)+(v>g+z)*(g+z))*.5
  x=np.linalg.solve(L+c*K*np.diag(mask),f*F+c*K*t)
  if max(abs(x-v))<1e-10:break
  v=x
 else:raise ValueError
 q=K*(np.maximum(v-g-z,0)+np.maximum(v-g+z,0))*.5
 assert abs(sum(q)-F)<1e-6 and max(v-d0)<1e-7 and max(abs(L@v+c*q-f*F))<1e-8
 return q,K*np.maximum(0,v-g+z),K*np.maximum(0,d0-g+z)
for t in read('ties/pitch.csv'):
 if t['k']=='300000':
  q,*_=verify(float(t['F']),np.linspace(0,float(t['lead_um']),n),0)
  assert max(abs(q-np.fromstring(t['q'],sep=' ')))<1e-6
print('pitch 18 OK')
checks=[]
for z,r in [(0,0),(.1,.1),(.2,.2),(.5,.5),(1.,1.)]:
 F=1800*1.05+20+u*11.55+U
 g=2*np.linspace(0,1,n)+np.r_[0,np.sign(T[0,1:-1])*r,0]
 q,x,m=verify(F,g,z)
 checks.append(dict(F=F,Z=z,R=r,actual=x.max(),linear=m.max(),peak=x.argmax()+1,full=sum(q>0),stress=x.max()/(pi*2.38*.25)))
print(checks);out('cases',checks)
design=[]
for Y in [940,1100]:
 for X in [1800,1900,2000]:
  for theta in [0,1,ang]:
   C=.05;err=20
   lo=X*(1-C)-err;hi=X*(1+C)+err;add=U+11.55*u
   fmax=hi+add;sec=cap(Y)-a*fmax
   maxret=(lo-1200)/u-21.55
   maxG=min((sec-.2*b-.2*K)/np.maximum(abs(w),1e-20))
   maxR=min((sec-2*abs(w))/(b+K))
   hiP=min((sec-2*abs(w)-.2*(b+K))/a)
   hiVM=A*sqrt(max(0,(.8*Y)**2-3*(hi*.4/W)**2))-fmax
   cold=(maxret-500*theta/360)*u
   lim=30+min(hiP,hiVM,cold)/(.385*u)
   design.append(dict(Y=Y,X=X,angle=theta,lo=lo,hi=hi,backoff=maxret*360/500,leadMax=maxG,profileMax=maxR,vmLimit=hiVM,toothLimit=hiP,coldLimit=cold,dTmax=lim,remaining=min(hiP,hiVM,cold)))
out('inverse',design)
