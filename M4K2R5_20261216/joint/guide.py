from pathlib import Path
from math import pi
import sys,os
import csv,hashlib,numpy as np
p=Path("E:/Paraxis/M4K2R4_20261216")
from datum import g,get,bolt,vol,valid
k4=Path("E:/Paraxis/M4K2R3_20261216")
ts={}
for z in csv.DictReader((k4/'mount_T.csv').open(encoding='utf-8-sig')):
 if z['scene']=='E0' and z['side']=='L' and z['typ']=='output':
  U=np.eye(4)
  U[:3]=np.array([[float(z['T%d%d'%(i,j)]) for j in range(4)] for i in range(3)])
  ts[z['m']]=U
fl=get(p/'K05U_flange.step')[0];arms=get(p/'K05U_arms.step');assert len(arms)==4
r=g.cut(bolt(10.23,[0,0,0],.5,2),bolt(6.55,[0,0,0],.4,2.1))
b=g.union(fl,r);assert valid(b)[:2]==(1,True)
w=g.STEPControl_Writer();assert int(w.Transfer(b,g.STEPControl_AsIs))==1 and int(w.Write('guide.step'))==1
c=get('guide.step');assert len(c)==1 and valid(c[0])[:2]==(1,True)
assert abs(vol(c[0])-vol(b))<.01
print('delta mm3',vol(c[0])-vol(fl),'grams',.0027*(vol(c[0])-vol(fl)),flush=True)
for i,x in enumerate(arms):
 y=g.tx(x,np.linalg.inv(ts[str(i+1)]))
 j=g.BRepAlgoAPI_Common(y,c[0]);assert j.IsDone()
 v=sum(abs(vol(a))for a in g.walk(j.Shape(),g.TopAbs_SOLID));assert v<1e-6
 d=g.dist(y,r);assert abs(d-.07)<1e-5
 print(i,v,d,flush=True)
