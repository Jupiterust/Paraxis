from core6 import *
from itertools import product
from math import pi
# exact integrated one-sided strips for prescribed tilt; solve via piecewise polynomial for uniform pressure slope
r=readcsv('interfaces.csv')
out=[]
for cat in ['foot','challenge','Q1','450']:
 q=max((x for x in r if x['group']==cat),key=lambda x:float(x['R']));R=float(q['R'])
 for theta,gap,k in product([0,.00025,.001],[0,.002,.005,.01,.04],[500,1000,3000]):
  # continuous pressure resultant for linear gaps. Finite enumerated active sets with closed-form polynomial
  segs=[(-2.8,-1,0),(-1,2.8,gap)];Q=R/(55*k)
  if theta==0:
   d=Q/1.8
   if d>gap:d=(Q+3.8*gap)/5.6
  else:
   vals=sorted(set(t-x*theta for l,h,t in segs for x in (l,h)));d=None
   for a,b in zip(vals,vals[1:]+[np.inf]):
    A=B=0;C=-Q
    for l,h,t in segs:
     for x,s in [(h,1),(l,-1)]:
      u=t-x*theta
      if u<=a:A+=s;B-=2*s*u;C+=s*u*u
    # numerator equation A d^2+B d+sum(u²) = 2 theta Q
    C+=Q*(1-2*theta)
    if abs(A)<1e-9 and abs(B)<1e-14:continue
    if A==0:z=[-C/B]
    else:
     disc=B**2-4*A*C
     if disc<0:continue
     z=[(-B+t*disc**.5)/(2*A) for t in [-1,1]]
    for v in z:
     if a-1e-10<=v<=b+1e-10:d=v;break
    if d!=None:break
   assert d is not None
  vals=[]
  for l,h,t in segs:
   if theta:l=min(h,max(l,(t-d)/theta))
   elif d<t:l=h
   F=55*k*((d-t)*(h-l)+theta*(h*h-l*l)/2)
   B=55*k*((d-t)*(h*h-l*l)/2+theta*(h**3-l**3)/3)
   vals.append((F,B,max(0,k*(d-t+h*theta)),h-l))
  RA,RB=vals[0][0],vals[1][0];assert abs(RA+RB-R)<1e-6
  moment=-sum(x[1]for x in vals);u=27.3;v=26.5
  out.append(dict(group=cat,R=R,gap=gap,k=k,mrad=theta*1000,RA=RA,RB=RB,contact=sum(x[3]for x in vals),peak=max(x[2]for x in vals),residual=moment/1000,Nface=abs(moment)*4*u/(u*u+v*v),shoulder_microm=theta*u*1000))
save6('balance.csv',out)
for x in out:
 if x['group'] in ('foot','challenge')and x['k']==1000 and x['mrad'] in [0,1]:
  print(x['group'],x['mrad'],x['gap'],*[round(x[w],4) for w in ['RA','RB','contact','peak','residual','Nface']])
# coupled clip on actual radial/axial pairing; envelopes for axis sign not imposed
for g0 in ['foot','challenge']:
 c=[x for x in r if x['group']==g0]
 for sign in [-1,1]:
  vals=[1.9*float(q['R'])*4*27.3/(27.3**2+26.5**2)+sign*float(q['Fy']) for q in c]
  print('combined full axial bound',g0,sign,max(vals))

