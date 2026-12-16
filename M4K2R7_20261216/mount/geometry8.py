from p8 import *
b=readmotor()[1];z=readmotor()[2]
for j in range(6):
 for i in (4,4.1,4.2,4.3,4.4,4.5):
  q=g.tx(cut(bolt(i,P,-36.1,-32.1),bolt(1.7,P,-37,-31)),turn(j))
  print('wall',j,i,vol(q)-V(share(q,b)),flush=True)
 if j:continue
 for y in [-32.1,-34.1,-35.1,-35.6,-36.1,-36.6,-37.1,-37.6,-38.1,-38.6,-39.1]:
  q=bolt(4,P,y,y+.01)
  print('plate',j,y,V(share(q,b))/.01,flush=True)
 for r in [4.1,4.2,4.3,4.4]:
  for y in [-5.5,-6.5,-8.5,-10.5]:
   q=cut(bolt(r,P,y,-4.5),bolt(2.9,P,-11,-4))
   print('body',r,y,vol(q)-V(share(q,z)),flush=True)

