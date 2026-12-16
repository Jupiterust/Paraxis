import csv,numpy as np
from math import pi,sqrt,acos
from pathlib import Path
def sec(r,h):
 t=acos(h/r)
 return np.array([r*r*(2*t-np.sin(2*t)),r**4*(3*t-2*np.sin(2*t)+.25*np.sin(4*t))/6])
# 4/3 integral sin^4 = .5t -sin2t/3+sin4t/24
def save(n,r):
 with open(n,'w',newline='')as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
out=[];secs=[]
for d,l in [(3,.25),(3,.32),(3.5,.32)]:
 H=d/2+.025+l
 A,I=sec(7,H)-sec(5.5,H)
 B,J=sec(5.38,d/2+.006)
 secs.append(dict(d=d,L=l,At=A,Wt=I/sqrt(49-H*H),Ac=B,Wc=J/sqrt(5.38**2-(d/2+.006)**2)))
save('sections.csv',secs);print(secs)
with open('E:/Paraxis/M4K2R6_20261216/dp/secondary.csv')as f:a=list(csv.DictReader(f))
assert len(a)==66000
def v(n):return np.array([float(x[n])for x in a])
def F(j):return np.c_[v('X'+j),v('Y'+j)]
u,w=F('1'),F('2');r=v('r')[:,None]
mag=lambda q:np.linalg.norm(q,axis=1)
P=np.maximum(mag(u),mag(w))
for b in (2.582,4.5):
 # reactions on pin at -b,+b
 a1=-(u+w)/2+r*(w-u)/(2*b);a2=-(u+w)-a1
 assert max(mag(r*(w-u)+b*(a2-a1)))<1e-6
 shear=np.maximum(P,mag(u+a1));mb=P*(r[:,0]-b)
 for name in ('ref','edge','hard','shift','offset'):
  for case in ('foot','challenge'):
   for sign in [1,-1]:
    idx=np.array([i for i,x in enumerate(a)if x['label']==name and x['group']==case and float(x['sign'])==sign])
    i=idx[P[idx].argmax()]
    pk=lambda t:max(t[idx])
    out.append(dict(label=name,group=case,sign=sign,b=b,idx=i,wall=P[i],other=min(mag(u[i:i+1])[0],mag(w[i:i+1])[0]),N=a[i]['N'],core=pk(np.maximum(mag(a1),mag(a2))),wallPressure=P[i]/4.5,coreP=pk(np.maximum(mag(a1),mag(a2)))/(3*2*(5.16-b)),bend3=pk(mb)*32/(pi*27),shear3=pk(shear)*16/(9*pi*3),bend35=pk(mb)*32/(pi*3.5**3)))
    if sign==1 and case=='challenge':print(name,b,*[round(out[-1][k],2)for k in ['wall','other','core','wallPressure','coreP','bend3','shear3','bend35']])
save('pin.csv',out)

