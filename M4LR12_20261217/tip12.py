from joint12 import *
from math import sqrt
# 0.65 through y cross-hole in pull pin. evaluate loss of section, z bending stress
Y,W=np.polynomial.legendre.leggauss(96)
u=Y*np.pi/2
r=.8;h=.325
zz=r*np.sin(u)
def band(l):
 a=np.arcsin(l/r);ang=Y*a
 return 2*a*W*r*r*np.cos(ang)**2,r*np.sin(ang)
da,z=band(h);I=np.pi*r**4/4-da@z**2;A=np.pi*r*r-da.sum()
e0=8.25-.325-7.60
print('pin net centre',A,I,'section ratios',A/(np.pi*r*r),I/(np.pi*r**4/4),'first hole at',e0)
# rigid translation until strip root (x=8.07) reaches cap at furthest possible |x| for y outside bore
t=.20;half=.18;room=sqrt(.325**2-t**2)-half
R=7.6;w=.82
first=8.07-sqrt(R**2-(w*w-t*t))
print('tabFirstCoupled',first,'pinMore',room,'total',first+room)
rr=[]
for offset in [0,.2,.325,.4,.45,.5,first,first+room,.65]:
 intrusion=max(0,offset-e0)
 # 1D fraction of cap-side axial line support adjacent to width cross-hole
 for typ in ['M','S']:
  L=2.38 if typ=='M'else 1.38
  for N in [69.473995444465,403.2538137827288]:
   rr.append(dict(name=typ,shift=offset,F=N,remStrip=first-offset,tipLoss=intrusion,capWall=2.09-intrusion,flangeLig=L,
    landIndex=N/(2*.25*2.09*L),reverseIndex=N/(2*.25*2.09*.78),bearingIndex=N/(.25*(2.09-intrusion)*1.6)))
write('tip',rr)

