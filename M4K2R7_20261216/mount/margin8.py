from p8 import *
a=get('P8C.step')[0]
for j in range(6):
 for R in ([4.1,4.2,4.3,4.4,4.5,4.51,4.6,4.8] if j==0 else [4.5,4.51]):
  v=g.tx(cut(bolt(R,P,-4.5,0),bolt(3.5,P,-5,.1)),turn(j))
  print(j,R,vol(v)-V(share(v,a)),flush=True)

