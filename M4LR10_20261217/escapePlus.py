from pathlib import Path
import sys
sys.path[:0]=['hub','hub/fix']
from key import *
halves=get("hub/fix/J10K.step")[:2]
rows=[]
def record(j,stage,dr,deg,part):
 for k,t in enumerate(halves):
  dist=g.dist(t,part)
  vol=common6(t,part) if dist<1e-6 else 0.
  rows.append(dict(j=j,stage=stage,dr=dr,angle=deg,k=k,gap=dist,V=vol))
for j in [0,1]:
 mid=h+.46+.45*j
 def pose(deg):
  B=Rotation.from_euler('y',-1.30,degrees=True).as_matrix()@Rotation.from_euler('z',deg,degrees=True).as_matrix()
  return xf(B,[0.,0.,h+.685]-B@np.array([0.,0.,mid]))
 for dr in np.linspace(.015,.19,18):
  record(j,'expand',dr,0,g.tx(keyed(j,9.6+dr),pose(0)))
 for dr in [.015,.19]:
  q=keyed(j,9.6+dr)
  for deg in [0,1,2,3,4,5,10,15,20,30,45,60,75,90,105,120,135,150,165,180]:
   record(j,'turn',dr,deg,g.tx(q,pose(deg)))
out10('escapePlus.csv',rows)
for key in ('expand','turn'):
 for d in (.015,.19):
  r=[x for x in rows if x['stage']==key and (key=='expand' or x['dr']==d)]
  print(key,d,max(r,key=lambda x:x['V']),min(r,key=lambda x:x['gap']))

