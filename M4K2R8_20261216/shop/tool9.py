from shop9 import *
a=get('P9E.step')[0]; rows=[]
for y,R,ds in [(-4.5,4.4,[2.5,2.6,3.,4.,6.]),(-7.5,4.4,[4.,6.,8.]),(-10.5,4.,[6.,8.]),(-32.1,3.4,[6.])]:
 for d in ds:
  shell=cut(bolt(R+d,P,-38,y),bolt(R,P,-39,y+1))
  for j in (range(6) if (y,d)in[(-4.5,2.5),(-4.5,3.),(-7.5,6.),(-10.5,6.),(-32.1,6.)] else range(2)):
   hit=V(share(g.tx(shell,turn(j)),a))
   rows.append(dict(j=j,y=y,R=R,d=d,hit=hit));print(rows[-1],flush=True)
tab('tool.csv',rows)
for j in range(6):
 for R in [4.5,4.51]:
  v=g.tx(cut(bolt(R,P,-4.5,0),bolt(3.75,P,-5,.1)),turn(j))
  print('rim',j,R,vol(v)-V(share(v,a)),flush=True)

