import math,csv
rows=list(csv.DictReader(open('split.csv',encoding='utf-8-sig')))
m=sum(float(r['g'])for r in rows)
cx=sum(float(r['g'])*float(r['cx'])for r in rows)/m;cz=sum(float(r['g'])*float(r['cz'])for r in rows)/m
print(m,cx,cz)
x1=83.5*math.cos(math.radians(110));x2=72*math.cos(math.radians(170))+13.5*math.sin(math.radians(170))
for mg,x in [(650,0),(650+m,cx*m/(m+650))]:
 w=.00981*mg/2
 R2=-w*(x-x1)/(x1-x2)
 R1=w-R2
 print(w,x1,x2,R1,R2,(x-x1)*w,(x-x1)*w*2)
 assert abs(R1*x1+R2*x2-w*x)<1e-8
E=69000;P=.650*9.81/2;L=176
I=(8*6**3-7*5**3)/12
print('runner point',I,P*L/4*3/I,P*L**3/(48*E*I))
I=(10*8**3-9*7**3)/12
print('bar root',I,-x1*P*4/I)
print('110 removal max n',60.5-11,72-11)
print('mass left',70.4754840864-m)
