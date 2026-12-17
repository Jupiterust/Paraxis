from couple8 import *
from itertools import product
rows=[]
for soft,loc,free,play in product([False,True],[.04,.05,.06],[.56,.58,.60],[.015,.025]):
 for pose,*_ in poses:
  for m in (0,1):
   y,a,S=case(pose,m,arm='P',free=free,loc=loc,play=play,soft=soft)
   rows.append(dict(soft=int(soft),loc=loc,free=free,play=play,pose=pose,mirror=m,**y))
wr('sorted',rows)
print(len(rows),min(x['spare']for x in rows),sum(x['hit']for x in rows))
for i in [0,1]:
 print('soft',i,min(x['spare']for x in rows if x['soft']==i))
for tag in ['PN','PS','PF','PE','P_smallSoft']:
 a=np.load(tag+'.npz')
 print(tag,[(int((a['spare'][k]<1e-8).sum()),round(float(a['spare'][k].min()),6)) for k in range(4)])
