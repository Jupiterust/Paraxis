from build16 import *
from scipy.integrate import quad
from math import pi,sqrt
rows=[];dims16=[];summary=[]
base=readparts('J15D35_fitted')
for tag,r in [('P',5.20),('G',5.16),('T',5.17),('S',5.17)]:
 parts=loadset('J16'+tag+'_fitted')
 added=0
 for key in keys:
  T=axis(*key);a,b=dims(key);z=a-3.45
  def loc(i):return g.tx(parts[key+'_'+i][0],np.linalg.inv(T))
  def check(item,test,q):
   v=loc(item)
   rows.append(dict(tag=tag,key=key,item=item,test=test,common=common6(v,q),dist=g.dist(v,q)))
  mask=g.cut(g.cyl(3.49,a-14.50,14.40),g.block(-4,-1.05,a-4.8,8,2.10,5))
  for k in ['monobloc','cap','tab','pull']:check(k,'sweep',mask)
  for R in [.80,.817,.825]:
   tool=g.cyl(R,z,25,-12,0,(1,0,0))
   for k in ['monobloc','cap']:check(k,'pin'+str(R),tool)
  for R in [r-.002,r+.002]:
   q=g.cyl(R,a-4.93,2.5)
   check('cap','low' if R<r else 'high',q)
  for k in ['cap','monobloc','pull','tab','sleeve']+(['shim'] if tag=='S'else []):
   ix=key+'_'+k
   v=precision(parts[ix][0])[0]-(precision(base[ix])[0]if ix in base else 0)
   target=0
   if k=='cap':
    target=pi*(5.20**2-r**2)*2.65-quad(lambda y:8*sqrt(.82**2-y*y)*(sqrt(5.2**2-y*y)-sqrt(r**2-y*y)),0,.82)[0]
    if tag=='S':target-=pi*(7**2-5.95**2)*.18
   if tag=='S'and k=='sleeve':target=-pi*(7**2-6.01**2)*.36
   if k=='shim':target=pi*(6.95**2-6.05**2)*.54
   dims16.append(dict(tag=tag,id=ix,delta=v,calc=target,err=v-target))
   added+=v*.00785
 print(tag,'dim',max(abs(t['err'])for t in dims16),flush=True)
 ch=added+4*.00785*pi*(5.58**2-5.20**2)*(-.05)
 for t in readcsv(old/'budget.csv')[-2:]:
  summary.append(dict(tag=t['tag'].replace('15D','16'+tag),vsD35=added,vsD=ch,net=float(t['net'])+ch,**{'m'+str(i):float(t['m'+str(i)])-ch for i in [210,220,230]}))
out10('geometry.csv',rows);out10('volume.csv',dims16);out10('budget.csv',summary)
assert max(abs(t['err'])for t in dims16)<1e-6
for t in rows:
 assert (t['common']>1e-6)==(t['test']in ('high','pin0.825')or(t['item']=='monobloc'and t['test']=='pin0.817')),t

