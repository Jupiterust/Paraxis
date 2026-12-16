import math,json,csv,itertools
import numpy as np
from pathlib import Path
from math import pi,sqrt,acos,degrees
def read(p):return list(csv.DictReader(open(p+'.csv',encoding='utf-8-sig')))
def save(p,r):
 with open(p+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,r[0].keys());w.writeheader();w.writerows(r)
def angle(r,t,a):return degrees(acos(t/r)-acos(a/r))
play=sum([angle(2.48/sqrt(3),1.24,1.25),angle(4/sqrt(3),2,2.02),angle(3.68,3.23,3.25)])
u=19.451753100968347
raw=json.load(open('mix.json'))
inc=max(max(np.subtract(r['bolt'],r['P'])) for r in raw)
print('peak increment',inc,'single/full',play,2*play)
d=2.38;A=pi*d*d/4;Z=pi*d**3/16;S=pi*d*.25
# solve distribution by compatibility of adjacent axial pitch and force balance
def shoot(y,g):
 def prop(F,q):
  z=[q]
  for i in range(10):
   t=sum(z)
   z.append(z[-1]+300000*(.5/210000*(t/(4*pi)-(F-t)/A)-g*.0001))
  return np.array(z)
 z=prop(y,0);d=prop(y,1)-z
 q=z+d*((y-z.sum())/d.sum())
 return q
for t in read('ties/pitch'):
 if t['k']=='300000' and abs(float(t['lead_um']))<=4 and t['contact']=='11':
  assert max(abs(shoot(float(t['F']),float(t['lead_um']))-np.fromstring(t['q'],sep=' ')))<1e-5
rows=[]
for sc,Y,loss,g in itertools.product([.03,.05,.1],[940,1100],[0,play,2*play],[-4,0,2,4]):
 lim=.8*Y;add=u*11.55+inc
 low=(1200+u*(21.55+loss*500/360))/(1-sc)
 a1=1/A**2+3*(.4/Z)**2
 b1=2*add/A**2;c1=(add/A)**2-lim**2
 shaft=(sqrt(b1*b1-4*a1*c1)-b1)/(2*a1)/(1+sc)
 q=shoot(2200,g);m=(shoot(2400,g)-q)/200
 f=min(lim*S,.8*900*pi*3*.25)/sqrt(3)
 limit=min(2200+(f-q)/m)
 upper=min(shaft,(limit-add)/(1+sc))
 for p in [low,upper]:
  F=p*(1+sc)+add
  assert min(shoot(F,g))>0
 rows.append(dict(sc=sc,Y=Y,angle=loss,lead=g,lo=low,upper=upper,span=upper-low,shaft=shaft,teeth=(limit-add)/(1+sc),peakAtLow=low*(1+sc)+add,control='shaft' if upper==shaft else 'teeth'))
 if sc!=.03 and Y==940 and g in [0,4]:print(sc,Y,round(loss,3),g,*[round(x,3)for x in (low,upper,upper-low)])
save('window11',rows)
for F in (2240.667655,1800*1.05+inc+u*11.55):
 print('F',F,'seat',F/(pi*(2.9**2-1.7**2)),'shear',max(shoot(F,4))/S,'root tension',F/A)
print('max threshold',.8*940/sqrt(3))
