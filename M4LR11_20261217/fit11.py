import math as m,csv
from pathlib import Path
def read(k):return list(csv.DictReader(open(k+'.csv',encoding='utf-8-sig')))
F=float(read('pins')[0]['F'])
rows=[]
for d in (1.32,1.45,1.60,1.80,2.0):
 # as-built hole diameters increased to keep same nominal gaps
 for inset in (1.2,1.6,1.8):
  for off in (0,.01,.025):
   rows.append(dict(pin=d,inset=inset,tol=off,capLand=inset-(d+.04)/2-1.5*off,shaftLand=inset+.35-(d+.03)/2-1.5*off,
    alignMin=.035-2*off,travelMax=.035+2*off,vm2mid=16*F*1.805/(m.pi*d**3),vm1outer=32*F*3.6/(m.pi*d**3),
    dPin4g=m.pi/4*(d*d-1.32**2)*15.6*4*.00785))
with open('fit.csv','w',newline='')as o:
 t=csv.DictWriter(o,fieldnames=list(rows[0]));t.writeheader();t.writerows(rows)
print([v for v in rows if v['tol']==.01 and v['inset']==1.6 and v['pin']==1.6])

