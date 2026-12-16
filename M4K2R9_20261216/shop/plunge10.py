from shop10 import *
rows=[]
for name,d,s in [('A',3,get('P10A.step')[0]),('B',4,get('head10B.step')[0])]:
 # root orbital radial d/2+4.4 through d/2+4.5; continuous axial from behind
 for j in range(6):
  for typ,r,z in [('edge',d/2,-4.5),('neck',d/2-.1,-7.7),('stem',d/2+.3,-10.7),('holder',7,-34.5)]:
   rin=4.4+d/2-r;rout=4.5+d/2+r
   shell=ann(rin,rout,-75,z) if rin>0 else bolt(rout,P,-75,z)
   hit=V(share(s,g.tx(shell,turn(j))))
   rows.append(dict(name=name,j=j,typ=typ,lo=rin,hi=rout,z=z,hit=hit))
  print(name,j,[x['hit']for x in rows[-4:]],flush=True)
tab('plunge.csv',rows)

