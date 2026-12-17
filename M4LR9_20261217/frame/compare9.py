from support import *
from math import *
a=list(csv.DictReader(open('../summary9.csv')))
T=max(float(i['T'])for i in a)
R=2.245;d=3.995-1.945;t=.675
def stress(L,b):return T/b*hypot(6*L/t**2,sqrt(3)*1.5/t)
ref=stress(.385,1.2)
h=stress(.4875,1.2)*1.2/ref
geom=[]
for c in [0,.025,.05,.06,.08,.09,.10]:
 width=2*sqrt(R*R-(d+c)**2)
 geom.append(dict(edge=c,width=width,bmatch=h,allowY=(width-h)/2))
wr('chord',geom)
compare=[]
for b in [1.2,1.42,1.45,1.50]:
 for style,L in [('R8',.385),('R9',.4875),('match',.3775)]:
  for offset in [0,.045,.09,.35]:
   q=L+offset;vm=stress(q,b)
   flex=T/b*(4*q**3/(200000*t**3)+1.2*q/(200000/2.6*t))
   compare.append(dict(style=style,b=b,overlap=sqrt(R**2-b**2/4)-d,shift=offset,l=q,vm=vm,linear_mm=flex,mean_pressure_09=T/(b*.09),critshift=t*t/6*sqrt((ref*b/T)**2-3*1.5**2/t**2)-L))
wr('compare',compare)
print(ref,h)
for i in compare:
 if i['shift']==0 and i['b']in [1.2,1.5]:print(i)

