from scan import *
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
f=data();m=poses()
h={r['uid']for r in readcsv('booleans.csv')}
cache={}
def world(s,k):
 if (s,k) not in cache:
  q=g.tx(f[native(k)],m[s][k]);box=Bnd_Box();BRepBndLib.AddOptimal_s(q,box,False,True)
  cache[s,k]=q,box
 return cache[s,k]
with open('expanded.csv','w',encoding='utf-8-sig',newline='')as w:
 out=csv.writer(w);out.writerow('uid scene a b common_mm3 method'.split())
 for i,r in enumerate(readcsv('near.csv')):
  u=r['uid']
  if u in h:continue
  h.add(u);s,a,b=r['scene'],r['a'],r['b']
  x,p=world(s,a);y,q=world(s,b)
  separated=p.IsOut(q)
  try:v=0 if separated else common6(x,y)
  except Exception:v='failed'
  out.writerow([u,s,a,b,v,'box'if separated else 'BRep'])
  if len(h)%100==0:w.flush()
  if len(h)%2000==0:print(len(h),flush=True)

