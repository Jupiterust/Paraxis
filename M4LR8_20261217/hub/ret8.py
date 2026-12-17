from math import pi,sin,sqrt,asin
import csv
def save(name,data):
 with open(name+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def read(name):
 return list(csv.DictReader(open(name+'.csv',encoding='utf-8-sig')))
E=210000.;w=.75;t=.60;I=w*t**3/12
L=10*(2*pi-2*asin(.65/10))
out=[]
for r0 in [9.90,9.95,9.98]:
 for r in [10,10.30,10.40]:
  k=1/r0-1/r;U=.5*E*I*L*k*k
  out.append(dict(freeR=r0,R=r,slot=2*r*sin((2*pi-L/r)/2),M=E*I*k,sigma=E*k*t/2,U=U,generalized=E*I*k*L/r**2))
  print(out[-1])
save('band',out)
# geometry
a=read('assemblyP')
for k in ('radial','rotation','J8'):
 x=[z for z in a if z['tag']==k and (z['fixed'][1]=='A' if k!='J8' else z['part'].endswith('wide'))]
 print(min(x,key=lambda u:float(u['minimum'])))
print(sum(float(x['net_g'])for x in read('J8')))
# trial 1/4 arc, no load assigned to retaining band
out=[]
for F in [42.17,69.47,150,284.14]:
 out.append(dict(F=F,seat=4*F/(pi*(6.98**2-6.825**2)-.20*.155),ring=4*6*F*3.47/(pi*13*1.36**2),washer=4*6*F*1.8/(pi*16.6*.50**2)))
 print(out[-1])
save('local',out)
