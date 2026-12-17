from math import *
import csv,numpy as np
from itertools import product
def read(k):
 with open(k+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
rows=read('E:/Paraxis/M4LR7_20261217/frame/roof')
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
 if dt==60:
  for F in [W,3*W]:
   pry=F*tan(radians(2));M=Mhook=F*1.1+pry*6.16
   print('at 60K',F,'effective',F/7.5/eff,'gap opening',pry,'tab combined',F/7.5+6*M/7.5,'thin section',F/(7.5*.435)+6*M/7.5/.435**2,'screw shear',F*4/pi/1.5**2)
  # 170 pull based on one M2 on loaded side of clamp, 2x for prying trial.
  for f in [abs(F2)/2,3*abs(F2),3*abs(F2)+3*2.6]:
   p=2*f
   print('pull trial',f,'M2 tension',p*4/pi/1.5**2,'thread',p/(.5*pi*1.7*2.0),'ear',p*6*2.65/5/1.5**2, "net",p*6*2.65/2.8/1.5**2, 'head pull',p/(pi/4*(3.8**2-2.2**2)))
for k,n in [('tool','d'),('paths','sep'),('sweep','sep'),('touch','hit')]:
 r=read("E:/Paraxis/M4LR7_20261217/frame/r"+k);print(k,len(r),min(float(i[n])for i in r if not i.get('n','').startswith('cap')),max(float(i[n])for i in r))

# 110-degree cap roof, simple strip under a centered vertical line
# external screw ears at t=±13.5 on both sides. m as lateral eccentricity.
P=3*abs(F1)+3*2.6
for span,t in [(12,.32),(26.13,.32),(26.13,.65),(26.13,1.50)]:
 for value in [abs(F1)/2,P]:
  area=10*t
  M=value*span/4
  print('roof probe',span,t,value,6*M/(10*t**2),value*span**3/(48*69000*(10*t**3/12)))
# Local thin section at main hook, max prying; sensitivity
for h in [.435,.415,.395]:
 for b in [7.5,3.75]:
  print('main hook width',b,'t',h,'3W sigma',F/(b*h)+6*Mhook/b/h**2)

