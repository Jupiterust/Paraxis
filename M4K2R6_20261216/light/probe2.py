from base7 import *
a=readmotor()[2]
for r in (3.6,3.8,4,4.5):
 m=cut(bolt(r,[53,0,0],-32.1,-4.5),bolt(2.3,[53,0,0],-33,-4))
 b=share(a,m);print(r,vol(m),vol(b),valid(b),g.box(b),flush=True)
 for y in (-5,-6,-8,-12,-20,-30):
  z=share(b,g.block(40,y,-10,25,.1,20))
  print(y,vol(z),g.box(z),flush=True)

