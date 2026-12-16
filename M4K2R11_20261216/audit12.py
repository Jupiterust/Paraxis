import math,csv,json,itertools
from pathlib import Path
from math import sqrt,pi
import numpy as np
def read(p):return list(csv.DictReader(Path(p+'.csv').read_text(encoding='utf-8-sig').splitlines()))
def write(p,d):
 with open(p+'.csv','w',encoding='utf-8-sig',newline='')as f:
  s=csv.DictWriter(f,list(d[0]));s.writeheader();s.writerows(d)
def close(x,y,t=1e-6):
 assert abs(x-y)<t,(x,y)
n=11;A=pi*2.38**2/4;W=pi*2.38**3/16
def profile(F,g):
 # solve 11 compatibility equations directly for bilateral combined tooth forces
 C=np.zeros((n,n));C[0]=1
 for i in range(1,n):
  C[i,i]=1/300;C[i,i-1]=-1/300
  C[i,:i]-=500/210000*(1/A+1/(4*pi))
 return np.linalg.solve(C,np.r_[F,-np.diff(g)-500/210000*F/A])
a=profile(1,np.zeros(n));b=profile(0,np.linspace(0,1,n))
R=np.array([profile(0,np.eye(n)[i]) for i in range(1,n-1)])
for i,t in enumerate(read('thread/influence')):
 for p,q in zip([a[i],b[i],abs(R[:,i]).sum()],[t['qF'],t['qG'],t['qR']]):close(p,float(q))
U=max(max(np.subtract(v['bolt'],v['P'])) for v in json.loads(Path('E:/Paraxis/M4K2R10_20261216/mix.json').read_bytes()))
u=19.451753100968347
add=U+u*11.55
def L(theta):return 1200+u*(21.55+500*theta/360)
def check(Y,q,G,dr,z):
 H=.8*Y
 B=q+add
 force=max(a*B+abs(b)*G+abs(R).sum(0)*dr+300*z)
 torque=W*sqrt(max(0,H**2-(B/A)**2)/3)-.4*q
 shear=.8*pi*.25*min(2.38*Y,3*900)/sqrt(3)-force
 return torque,shear
for t in read('thread/bounds'):
 Y,ang,G,dr,z,lo,hi=[float(t[j]) for j in ('Y','angle','G','R','Z','L','H')]
 close(lo,L(ang));close(min(check(Y,hi,G,dr,z)),0)
print('thread coefficients and 48 envelopes verified',U)
for t in read('bounds/limits'):
 def table(n):return np.array([[float(q[j]) for j in 'abc'] for q in read('bounds/'+n) if q['arm']==t['arm'] and q.get('group',t['group'])==t['group']])
 m=table('heads');w=table('remote')
 corners=np.array(list(itertools.product([-1,1],repeat=6)))
 co=w[:,None]+float(t['P'])*((1+float(t['dev'])*corners)@m)
 close((co[:,:,0]-22*np.linalg.norm(co[:,:,1:],axis=2)).min(),float(t['reserve']))
print('contact extrema 48 verified')
for t in read('bounds/pinForce'):
 close(float(t['p']),max(abs(float(t['R1'])),abs(float(t['R2'])))*(1 if t['slope']=='flat' else 2)/(3*5.156))
print('pin pressure 120 verified')
for t in read('plate12'):
 close(float(t['A']),{'orig':22.8,'H':15.6,'R':15.6+1.9*(8+7.2-7.2)/2}[t['name']])
play=2*(math.degrees(math.acos((1.75**2+.8**2-1.32**2)/2.8)-math.acos((1.75**2+.8**2-1.30**2)/2.8))+0.8102664540990346+.656750199427247)
print('Lock12',play,L(play),L(play)-L(0))
out=[]
for Y,X,theta in itertools.product([940,1100],[1700,1750,1800,1900,2000],[0,1,4.9496235900093195,play]):
 lo=X*.95-20;hi=X*1.05+20
 budget,tooth=check(Y,hi,2,.2,.2)
 out.append(dict(Y=Y,X=X,theta=theta,cold=lo-L(theta),extraTorque=budget,tooth=tooth,high=hi+add,angleMax=(lo-L(0))*360/(u*500)))
 if X==1900 and Y==1100:print(out[-1])
write('envelope',out)
print('OK')
