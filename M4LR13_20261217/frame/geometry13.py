from retain13 import *
# Local nominal profile projection of the right wing of the right-hand groove.
# Simulate pin shift relative to fork and washer, independent registration.
f,z=pair()
x=5.5; R=2.25; w=1.9350;r=1.89
T=83.26376417377902
rows=[]
for move in [0,.16]:
 for shift in [0,-.03,-.040]:
  for b,mode in [(1.2,'center'),(.6,'end')]:
   d=w-shift
   last=np.sqrt(R*R-d*d)
   high=last if mode=='end'else b/2
   rr=g.cyl(R,.4,.10,x+shift,move)
   cut=g.block(x+shift,move+high-b,.4,3,b,.1)
   core=g.BRepAlgoAPI_Common(rr,cut).Shape()
   area=common6(core,f)/.10
   s=np.linspace(high-b,high,32769)
   g0=np.sqrt(np.maximum(0,w*w-np.minimum(s+move,0)**2))-shift
   calc=np.trapezoid(np.sqrt(R*R-s*s)-g0,s)
   print(mode,move,shift,area,calc,area-calc,flush=True)
   assert abs(area-calc)<1e-5
   rows.append(dict(mode=mode,shift=shift,move=move,area=area,integral=calc,pressure=T/area,error=area-calc))
out10('projection.csv',rows)


