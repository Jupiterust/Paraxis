from math import *
import csv
rows=list(csv.DictReader(open('lock.csv',encoding='utf-8-sig')))
m=sum(float(r['g']) for r in rows)
x=sum(float(r['cx'])*float(r['g'])for r in rows)/m
z=sum(float(r['cz'])*float(r['g'])for r in rows)/m
X1=83.5*cos(radians(110));X2=72*cos(radians(170))+13.5*sin(radians(170))
W=.00981*(650+m)
F2=(W*X1-.00981*m*x)/(X1-X2)/2;F1=W/2-F2
print('m,cx,cz,1,2',m,x,z,F1,F2)
for mg in [0,1]:
 for k,F in zip((110,170),(F1,F2)):
  # single anti-slide split tab under full weight equivalent along Y
  # Quintic at s=(dy-6)/4
  delta=lambda s:.7*s**3*(10-15*s+6*s*s)
  u=(8.3-6)/4
  lo=0.;hi=1.
  for j in range(60):
   a=(lo+hi)/2
   if delta(a)<.30:lo=a
   else:hi=a
  slope=.7*30*a**2*(1-a)**2/4
  if mg==0:print('clearance at lip, axial gap, slope',delta(u)-.3,8.3-(6+4*a),slope)
  side=mg*W
  # upper estimate opening load if one screw takes vertical plus whole wedge
  cam=side/slope
  P=abs(F)+cam
  print('load',k,side,'pry',cam,'probe',P,'M2 A1.5',P/(pi*1.5**2/4),'head_ann',P/(pi*(3.8**2-2.2**2)/4),'thread 1.6x1.8 half',2*P/(pi*1.6*1.8),'root',P*2.65*6/5,'corner lift proxy',P*2.65*6/(5*.5**2),'tab',6*cam*3.3/(5*.7**2))
print('tool',min(float(q['d'])for q in csv.DictReader(open('tool.csv',encoding='utf-8-sig')) if not q['n'].startswith('cap')))

