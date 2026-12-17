from thread import *
def seg(r,x):
 if x>=r:return 0,0
 if x<=-r:return pi*r*r,0
 a=sqrt(r*r-x*x)
 return r*r*acos(x/r)-x*a,2*a**3/3
def ann(x):
 (a,b),(c,d)=seg(D/2,x),seg(d1/2,x)
 return a-c,b-d
def best(p,e):
 if p<1e-5:return None,None
 if e>=D/2:return None,None
 lo,hi=-D/2,D/2
 for _ in range(48):
  x=(lo+hi)/2
  a,b=ann(x)
  if b<e*a:lo=x
  else:hi=x
 assert abs(b/a-e)<1e-6
 return p/(3*a),x
o=[]
for t in data:
 if t['case']=='j13_retract':continue
 p,x=best(t['P'],t['e'])
 o.append({k:t[k]for k in ['case','key','tag','P0','P','M','e','mean','bestPeak','neck']}|dict(cut=x,minPeak3=p,minPeak2=1.5*p,firstHalf=1.5*p))
write('annular',o)
for P in [0,250,500,1000,2000,4000]:
 z=[t for t in o if t['case']=='j13' and t['P0']==str(P)]
 b=max(z,key=lambda t:t['minPeak3'])
 v=next(t for t in z if t['tag']=='RS'and t['key']=='LC')
 print(P,b['tag']+b['key'],b['minPeak3'],v['minPeak3'],v['mean'],v['cut'])

