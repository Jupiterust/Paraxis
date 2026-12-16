from base7 import *
s=readmotor()[2];a=get('P7W.step');p=[53,0,0]
b=cut(bolt(4.1,p,-27,-16),bolt(4,p,-28,-15))
d=[]
for j in range(6):
 q=g.tx(b,turn(j));d.append(q)
 print(j,vol(q),vol(q)-V(share(q,s)),V(share(q,a[1])),V(share(q,a[14+j])),flush=True)
export('bond.step',d)
Y=53;A=2*pi*4*11
for T in [11048,35612]:
 for n in [1,3,6]:
  print(T,n,T/n/Y/A,T/n/Y/(8*11))

