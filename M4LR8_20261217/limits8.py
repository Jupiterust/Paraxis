from couple8 import *
from itertools import product
rows=[]
# no floating contact challenge: take actual acting stop via feasible interval, derive joint clearance required
for soft,loc,play,mu,law in product([False,True],[.02384,.04,.05,.06,.07616],[.015,.025],[0,.005,.02],['edge','strip']):
 if not mu and law=='edge':continue
 for pose,i,j in poses:
  for m in [0,1]:
   y,a,S=case(pose,m,'P',free=2,loc=loc,play=play,soft=soft,mu=mu,law=law)
   for k in range(4):
    t=a['spare'][k].argmin()
    required=2-a['spare'][k,t]
    rows.append(dict(pose=pose,mirror=m,soft=int(soft),loc=loc,play=play,mu=mu,law=law,name=stations[k],ix=a['ix'][t],needed=required,atMin=.53384-required,atNom=.58-required,atSorted=.56-required,slide=abs(a['z'][k]).max(),reaction=abs(a['w'][float_ids[k],0]).max(),E=y['E'],p=y['pressure']))
wr('limit',rows)
for soft in [0,1]:
 for loc in [.02384,.04,.05,.06,.07616]:
  t=[r for r in rows if r['soft']==soft and r['loc']==loc]
  z=max(t,key=lambda r:r['needed'])
  print(soft,loc,z['name'],z['ix'],z['mu'],*[round(z[k],5)for k in ('needed','atMin','atSorted')])
for n in stations:
 t=[r for r in rows if r['soft']==1 and r['name']==n]
 print(n,max(t,key=lambda r:r['needed']))
