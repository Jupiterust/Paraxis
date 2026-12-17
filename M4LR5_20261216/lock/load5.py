from math import *
import csv,sys
F=float(sys.argv[1]) if len(sys.argv)>1 else 80.65
R=2.25; r=2.01; a=2.33
# Area remaining under shoulders for two straight wings only
wing=lambda u:R*R*acos(u/R)-u*sqrt(R*R-u*u)
print('F',F,'nominal area',wing(r)+pi*(R**2-r**2)/2)
out=[]
for t,ex,ew,fy,arms,width in [('half',0,0,0,1,pi*r),('two_wings',.06,.08,.63,2,1.20),('one_wing',.06,.08,.63,1,1.20)]:
 d=r+ex;L=a+ew-d
 # conservative lever also report worst combined radial reach from small-r edge
 lmax=a+ew-r+ex
 B=arms*width
 A=pi*(R**2-r**2)*.5 if t=='half'else arms*wing(d)
 p=1/A
 tau=1.5/(B*.6)
 bend=6*lmax/(B*.6**2)
 vm=hypot(bend,sqrt(3)*tau)
 out.append(dict(case=t,T_N=F,area=A,arm=lmax,width=B,p_N=p,bend_N=bend,tau_N=tau,screen_N=vm,pressure=p*F,bend=bend*F,tau=tau*F,screen=vm*F))
with open('axial.csv','w',newline='') as f:
 c=csv.DictWriter(f,fieldnames=out[0]);c.writeheader();c.writerows(out)
print('axial',out)
print('flat_extension_mm',pi*.6/2+.68,'fiber strain',.12/.60)
# lateral pry root lever from sheet midplane to loaded point ~0.80, single ear
for count in [1,2]:
 k=6*.8/(count*4*.24**2)
 print('tabs,MPa/N,10N,20N',count,k,k*10,k*20)
print('travel to rear stop',4.0-3.45+.08,'bottom under key',3.52+sqrt(.48**2-(.72-.24)**2)-3.45)
print('opening-side wing overrun after stop',3.45-.63-sqrt(R**2-(r-.06)**2))
print('lower edge gap when key against shoe',3.52-3.45-.08)
print('full land remaining behind inner shoulder if overall key floated inward',3.45-.63-R)
