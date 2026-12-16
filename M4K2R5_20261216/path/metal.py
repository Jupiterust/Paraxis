from path6 import *
def local(t):
 shell=readmotor()[2]
 top=g.block(-66,-t,-66,132,12,132);pmask=g.block(-66,-t-.20,-66,132,12,132)
 for n in range(6):
  top=g.union(top,g.tx(g.block(49.6,-33,-6,12,30,12),turn(n)))
  pmask=g.union(pmask,g.tx(g.block(49.4,-33,-6.2,12,30,12.4),turn(n)))
 alu=share(shell,top);poly=share(shell,g.block(-66,-31.6,-66,132,33,132));poly=cut(poly,pmask)
 front=share(shell,g.block(-66,-t,-66,132,12,132))
 print('t',t,'front/metal/remainder',*[vol(u) for u in [front,alu,poly]],'removed',vol(shell)-vol(alu)-vol(poly),valid(alu),valid(poly),flush=True)
 if t==8.5:
  poly0=poly
 for n in range(6):
  p=[53,0,0]
  alu=cut(alu,g.tx(bolt(3.5,p,-2.1,1),turn(n)))
 print('machined',valid(alu),valid(poly),flush=True)
 return alu,poly
if __name__=='__main__':
 for t in (8.5,6.5,4.5):local(t)





