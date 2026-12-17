from math import *
import csv,numpy as np
from itertools import product
def read(k):
 with open(k+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
rows=read('lock')
m=sum(float(r['g'])for r in rows)
x,y,z=[sum(float(r['g'])*float(r['c'+k])for r in rows)/m for k in 'xyz']
print('mass and cg',m,x,y,z)
X1=83.5*cos(radians(110));X2=72*cos(radians(170))+13.5*sin(radians(170))
W=.00981*(650+m)
X=x*m/(650+m);Y=y*m/(650+m);Z=(z*m+650*136)/(650+m)
print('W CGcombined',W,X,Y,Z,'support',X1,X2)
F2=W*(X1-X)/(X1-X2);F1=W-F2
print('gravity mean',F1/2,F2/2,'Y imbalance +',Y*W/176)
for t in [-12.79,12.79]:
 xx=78.5*cos(radians(110))-t*sin(radians(110));zz=78.5*sin(radians(110))+t*cos(radians(110))
 print('eccentric',xx,zz,W*(Z-zz),W*(Z-zz)/176,W*(X-xx),W*(X-xx)/176)
for dt in [0,40,60,80]:
 h=23e-6*dt
 q=.065+.02+.01+13.1*h
 # centered radial tolerance and potential total lateral excursion of opposite edge
 shift=2*(.065+.02+13.1*h)+.01
 eff=.42-shift-.03-.10
 print('dt',dt,'min gaps',.065-.03-13.1*h,.100-.03-13.1*h,'fixed side centered max',q,'free axial',1-.16-.06-.10-176*h,'full play',shift,'engaged',eff,'to thin zone',.28-shift-.03)
 if dt==40:
  for F in [W,3*W]:
   pry=F*tan(radians(2));M=F*1.1+pry*6.16
   print('at 40K',F,'effective',F/7.5/eff,'gap opening',pry,'tab combined',F/7.5+6*M/7.5,'thin section',F/(7.5*.435)+6*M/7.5/.435**2,'screw shear',F*4/pi/1.5**2)
  # 170 pull based on one M2 on loaded side of clamp, 2x for prying trial.
  for f in [abs(F2)/2,3*abs(F2),3*abs(F2)+3*2.6]:
   p=2*f
   print('pull trial',f,'M2 tension',p*4/pi/1.5**2,'thread',p/(.5*pi*1.7*2.0),'ear',p*6*2.65/5, 'head pull',p/(pi/4*(3.8**2-2.2**2)))
for k,n in [('tool','d'),('paths','sep'),('sweep','sep'),('touch','hit')]:
 r=read(k);print(k,len(r),min(float(i[n])for i in r if not i.get('n','').startswith('cap')),max(float(i[n])for i in r))
# Rigid-tray first order fit, y fixed at -88, allow rotation and translation; all loads from previous I
d=np.load('E:/Paraxis/M4LR5_20261216/I.npz')
x=d['X'];u=d['D'].reshape(len(x),6,832)
def Xmat(p):
 a,b,c=p
 return np.c_[np.eye(3),[[0,c,-b],[-c,0,a],[b,-a,0]]]
origin=np.array([0,-88,0]);data=[]
for ang,y,sn,sy,st in product([110,170],[-88,88],[-1,1],[-1,1],[-1,1]):
 n=np.array([cos(radians(ang)),0,sin(radians(ang))]);t=np.array([-n[2],0,n[0]]);e=np.array([0,1,0])
 base=72*n+(y+sy*6)*e
 k=np.linalg.norm(x-base,axis=1).argmin();assert np.linalg.norm(x[k]-base)<1e-6
 p=base+sn*11*n+st*13*t
 data.append((y,p,n,t,Xmat(p-base)@u[k],ang))
# Fit both radial components and fixed end axial positions, evaluate extremes.
results=[]
for dt in [-60,-40,0,40,60]:
 A=[];b=[];end=[]
 for y,p,n,t,U,angle in data:
  R=Xmat(p-origin);rhs=U-23e-6*dt*(p-origin)[:,None]
  for v in [n,t]+[e]*(y<0):
   w=1 if v is n else 5 if v is t else 4;A.append(w*v@R);b.append(w*v@rhs)
  end.append((R,rhs))
 q=np.linalg.lstsq(A,b,rcond=None)[0]
 margins=[]
 for (y,p,n,t,U,angle),(R,rhs) in zip(data,end):
  diff=R@q-rhs
  margins.append([np.minimum(.13-.03-abs(n@diff),(.065 if y<0 else .10)-.03-abs(t@diff)),((.16 if angle==110 else .40)-.06 if y<0 else 1-.10)-abs(e@diff)])
 margins=np.array(margins)
 for mask in range(16):
  ii=np.arange(mask,832,16)
  M=margins[:,:,ii]
  j,i=np.unravel_index(M[:,0].argmin(),M[:,0].shape)
  results.append(dict(dt=dt,mask=mask,cases=len(ii),rad=M[:,0].min(),ax=M[:,1].min(),miss=(M[:,0].min(0)<0).sum(),case=ii[i],side=data[j][0],rail=data[j][-1]))
  if mask in [6,14]:print(results[-1])
with open('anis.csv','w',newline='')as f:
 w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
