"""Station in local coordinates. Check extraction after fully straightening both tabs."""
from retain13 import *
p,z=pair()
base=g.BRepAlgoAPI_Common(z,g.block(-10,-3.20,-1,20,8,3)).Shape()
length=np.pi*(.92+.25/2)/2+.47
for x in [-5.5,5.5]:
 base=g.union(base,g.block(x-3,-3.20-length,0,6,length,.25))
pins=[g.union(g.cyl(1.89,.27,.92,x,0),g.cyl(2.25,1.19,.81,x,0)) for x in [-5.5,5.5]]
rows=[]
for y in [0,.1,.16,.20,.4,.6,.8,1.,2.,4.,5.34,5.35,7.]:
 q=g.tx(p,xf(np.eye(3),[0,-y,0]))
 for i,s in enumerate([*pins,z,base]):
  hit=common6(q,s)
  rows.append(dict(stroke=y,object=['pin0','pin1','folded','flat'][i],V=hit))
  if i!=2:assert hit<1e-7
for z0 in [0,.1,.5,1,1.5,2.,2.1]:
 q=g.tx(base,xf(np.eye(3),[0,0,z0]))
 for i,s in enumerate(pins):
  hit=common6(q,s)
  rows.append(dict(stroke=z0,object='lift_pin'+str(i),V=hit))
  assert hit<1e-7
out10('strip.csv',rows)
print(length,len(rows),next(a for a in rows if a['V']>1e-7))
# Nominal pad to wing area, one wing only. Pad and fork axes coincide.
out=[]
for move in [0,.16]:
 for shift in [0,-.03,-.04]:
  for b,mode in [(1.2,'center'),(.6,'end')]:
   last=np.sqrt(2.25**2-(1.935-shift)**2)
   top=last if mode=='end' else b/2
   s=np.linspace(move+top-b,move+top,32769)
   I=np.trapezoid(np.sqrt(2.685**2-s*s)-np.sqrt(2.375**2-s*s),s)
   slab=g.block(5.5,min(s),.251,3.1,b,.01)
   patch=g.BRepAlgoAPI_Common(z,slab).Shape()
   measured=common6(g.tx(patch,xf(np.eye(3),[0,0,.3])),p)/.01
   assert abs(I-measured)<1e-7
   out.append(dict(move=move,shift=shift,mode=mode,area=measured,integral=I,error=measured-I))
out10('pad.csv',out)
print(len(out),max(abs(a['error']) for a in out))

