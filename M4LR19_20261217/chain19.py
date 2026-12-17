from audit17 import *
from math import pi,sin,cos,radians,sqrt,asin,degrees
from itertools import product
# Direct face referencing. All lengths mm, dimensions as per J18C.
out=[]
for h,tilt,planeError,outError in product([.96,.97,.98,1.],[0,.03,.05,.10],[-.028,.028],[-.005,.005]):
 p=4.60+planeError;l=5.64+outError
 a=radians(tilt)
 proj=h*cos(a)+15.69*sin(a)
 fixed=4.635+.97/2
 low=p+proj/2;high=l-proj/2
 out.append(dict(h=h,tilt=tilt,face=p,rear=l,start=low,end=high,span=high-low,nominal=min(fixed-low,high-fixed),individual=(high-low)/2,with3=(high-low)/2-.003,travel=l-p-h))
write('stroke',out)
for h in (.96,.97,.98,1):
 s=[r for r in out if r['h']==h and r['tilt']==.05]
 print(h,[round(min(t[k]for t in s)*1000,3)for k in ('nominal','individual','with3')])
out=[]
# independent plier hole capture vs channel angular margin
for delta in [0,.025,.05,.075,.10,.125]:
 for spread in [0,.85]:
  r=5.935;u=r*sin(radians(19))+spread;v=r*cos(radians(19));w=math.hypot(u,v)
  for deg in [0,.25,.4,.5,1,1.5,3,5]:
   t=radians(deg)
   miss=2*w*sin(t/2)+delta
   channel=min(3.8-.45-u*cos(t)-v*sin(t),v*cos(t)-u*sin(t)-.45-4.65,7.5-.45-v*cos(t)-u*sin(t))-delta
   out.append(dict(err=delta,spread=spread,deg=deg,hole=.15-miss,channel=channel,allow=degrees(2*asin((.15-delta)/2/w))))
write('pickup',out)
for s in out:
 if s['err']==.10 and s['deg']==.4:print(s)
for L in [55,160]:
 I=10*7**3/12
 print('3um',L,.003*3*210000*I/L**3)
old=Path('E:/Paraxis/M4LR18_20261217')
F=69.473995444465;U=22.267308299219483
rows=[]
for t in read('joint/cases'):
 d=N(t,'disp')*.001
 local=703/d
 for series in [0,1/50000,1/20000]:
  ke=1/(1/local+series)
  for travel,eta in product([.027,.113],[0,.05,1]):
   p=F+sqrt(F**2+2*ke*(F*travel+eta*U))
   rows.append(dict(file=t['file'],stroke=travel,eta=eta,series=series,K=ke,prior=travel*F+eta*U,p=p,contact=p/703*N(t,'ringPmax'),seat=p/local))
write('transfer',rows)
print([(r['file'],round(r['K']),round(r['p'],2),round(r['contact'],2))for r in rows if r['stroke']==.113 and r['eta']==.05 and r['series']==0 and r['file'][5] in '187'])
