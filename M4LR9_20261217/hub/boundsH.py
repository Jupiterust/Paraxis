from math import sin, cos, pi, radians
import csv
E=210000.;w=.35;R=10.;I=w*.6**3/12;It=w*.32**3/12
rows=[]
for b in [30.,45.,60.,90.,120.]:
 theta=radians(b);end=.1
 def Ct(x):return 1.5*x-2*sin(x)+sin(2*x)/4
 def Cr(x):return x/2-sin(2*x)/4
 def f(M,x):return R**3/E*((M(x)-M(end))/I+M(end)/It)
 for direction,M in [('peel',Cr),('part',Ct)]:
  gap=.08 if direction=='peel'else .55
  F=gap/f(M,theta)
  def m(t):return F*R*(sin(t)if M==Cr else 1-cos(t))
  rows.append(dict(b=b,mode=direction,gap=gap,N=F,MPaMain=6*m(theta)/(w*.6**2),MPaToe=6*m(end)/(w*.32**2)))
def out(name,r):
 with open(name+'.csv','w',newline='')as f:
  wr=csv.DictWriter(f,fieldnames=r[0]);wr.writeheader();wr.writerows(r)
out('boundsH',rows)
for r in rows:
 if r['b']==60:print(r)
rows=[]
for b in [.175,.35]:
 for F in [1.,2.,5.]:
  for lever in [.76,.56]:
   rows.append(dict(mm=b,N=F,lever=lever,bend=6*lever*F/(b*.2**2),shear=1.5*F/(b*.2),corner_p=F/(b*.10)))
out('capH',rows)
for r in rows:
 if r['N']==1 and r['lever']==.76:print(r)
print('expansion MPa',E*.30*(1/9.95-1/10.7))
a=list(csv.DictReader(open('pathH.csv',encoding='utf-8-sig')))
print(len(a),min(float(x['gap'])for x in a if x['mode']=='axial'))
