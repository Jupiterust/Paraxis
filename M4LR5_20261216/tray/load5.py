from math import *
import csv
from pathlib import Path
def read(p):return list(csv.DictReader(open(p+'.csv',encoding='utf-8-sig')))
a=read('lock')
m=sum(float(r['g'])for r in a)
x,y,z=[sum(float(r['g'])*float(r['c'+k])for r in a)/m for k in 'xyz']
print('mass; cg',m,x,y,z)
for r,f in [(3,'split'),(4,'lock')]:
 mm=sum(float(t['g'])for t in read('E:/Paraxis/M4LR'+str(r)+'_20261216/tray/'+f))
 print('old',r,mm,m-mm)
X1=83.5*cos(radians(110));X2=72*cos(radians(170))+13.5*sin(radians(170))
W=.00981*(650+m)
X=x*m/(650+m);Y=y*m/(650+m);Z=(z*m+650*136)/(650+m)
print('W,CGcombined',W,X,Y,Z,'support',X1,X2)
F2=(W*X1-W*X)/(X1-X2);F1=W-F2
print('gravity mean',F1/2,F2/2,'Y imbalance +',Y*W/176)
# one axial probe at center vs single fixed shoulder reaction
for t in [-12.775,12.775]:
 xx=78*cos(radians(110))-t*sin(radians(110));zz=78*sin(radians(110))+t*cos(radians(110))
 print('shoulder x,z; required roll couple moment and additional vertical reaction; yaw moment and horizontal reaction',xx,zz,W*(Z-zz),W*(Z-zz)/176,W*(X-xx),W*(X-xx)/176)
# dimensional allowance and single-face probe
eff=.45-.09-.03-.10
for F in [W,3*W]:
 pry=F*tan(radians(2));T=F*(.275+.55)
 M=T+pry*3.66
 print('probe',F,'nom,eff',F/6/.45,F/6/eff,'pry',pry,'tab combined normal direct+bend',F/(6*1.1)+6*M/6/1.1**2,'root thin',F/(6*.45)+6*M/6/.45**2,'M2 screw nominal shear',F*4/pi/1.5**2)
print('worst closure',.05-.02-.01-13*23e-6*40);print('lost contact',.05+.02+.01+13*23e-6*40)
for dt in [20,40,80,120,160]:
 d=176*23e-6*dt
 print('dT',dt,d,'free',1-.16-.06-.10-d,'zero-slip pair restrained',2*(48-7*5)*69000*23e-6*dt)
for k,n in [('tool','d'),('paths','sep'),('sweep','sep'),('touch','hit')]:
 rows=read(k);print(k,len(rows),min(float(i[n])for i in rows if not i.get('n','').startswith('cap')))
print([r for r in read('frame') if float(r['common'])>1e-7])

