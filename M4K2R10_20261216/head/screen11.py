import math as m,csv
from pathlib import Path
L=2230.15615; E=19.451753
pi=m.pi
rows=[]
for part,R,t,w,d in [('Head10',2.8,2.25,1.45,1.7),('Head11',2.9,2.8,1.45,1.7)]:
 p=L/(pi*(R*R-d*d));r=1.50
 M=p*((R**3-d**3)/3-r*(R**2-d**2)/2)/r
 rows.append(dict(name=part,seat=p,shear=L/(pi*3*t),shearFloor=L/(pi*3*(t-w)),radialStrip=6*M/t**2,floor=t-w,web=r-1.25*2/m.sqrt(3)))
def table(name,rows):
 for q in rows:print(q)
 with Path(name+'.csv').open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
table('headLoad',rows)
def angle(R,a,b):return m.degrees(m.acos(a/R)-m.acos(b/R))
g1=angle(2.48/m.sqrt(3),1.24,1.25)
g2=angle(4/m.sqrt(3),2,2.02)
g3=angle(3.68,3.23,3.25)
for n in [1,2]:
 g=n*(g1+g2+g3);disp=500*g/360
 print('gaps',g1,g2,g3,n,g,disp,disp*E)
for T in [100,500,1000]:
 print('trial T',T,16*T/pi/2.48**3,T/(1.24/m.sqrt(3)),T/(2/m.sqrt(3)),T/m.sqrt(3.68**2-3.23**2))
print('cap seat',L/(pi*(3.68**2-2.9**2)-2*(3.68**2*m.acos(3.23/3.68)-3.23*m.sqrt(3.68**2-3.23**2))))

