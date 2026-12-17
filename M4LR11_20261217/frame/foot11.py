from wing11 import *
# Actual planar contact footprint for a displaced fork in the local x > 0 half.
# Positive y opens the slot. No rear-face contact is assumed to carry the load.
T=next(r['T']for r in rows if r['tag']=='RN')
def integral(radius,lo,hi,cut,dy,flat):
 y=np.linspace(lo,hi,32769)
 left=np.sqrt(np.maximum(cut**2-np.minimum(0,y+dy)**2,0))if not flat else np.ones_like(y)*cut
 right=np.sqrt(np.maximum(0,radius**2-y*y))
 # distance from shaft axis to active fork side, cut includes radial offset
 L=np.maximum(0,right-(left+radial))
 return np.trapezoid(L,y),np.trapezoid(L*(right-.5*L),y)/np.trapezoid(L,y)
foot=[];sweep=[]
for s,r,w,a,b in [('R10',1.945,1.9975,2.385,3.075),('R11',1.885,1.9375,2.375,2.575)]:
 radial=w-r;d=w+radial
 for name,lo,hi in [('center',-.6,.6),('tip',sqrt(R*R-d*d)-.6,sqrt(R*R-d*d)),('half',-.30,.30)]:
  for dy in [0,.16,.25,.50,.60]:
   for flat in [0,1]:
    A,Xp=integral(R,lo,hi,w,dy,flat)
    # pad centred on pin, adverse x offset 0.0475. Upper and lower y bounds here are referred to pin.
    y=np.linspace(lo,hi,32769)
    x1=np.sqrt(a*a-y*y)+.0475;x2=np.sqrt(b*b-y*y)+.0475
    Aback=np.trapezoid(x2-x1,y)
    Xback=np.trapezoid((x2**2-x1**2)/2,y)/Aback
    # For narrow ring and extended fork offsets, check pad lies on active wing.
    assert min(x1)>d
    foot.append(dict(style=s,name=name,lo=lo,hi=hi,move=dy,flat=flat,A=A,p=T/A,pressureRatio=T/A/(T/Aback),X=Xp,Ab=Aback,pback=T/Aback,xb=Xback,lever=Xback-Xp,vm=stress(T,.875,hi-lo,Xback-Xp)))
  # discrete ring span study. Compare only scalar indicators, not equivalent allowables.
  for span in [.10,.15,.20,.25,.30,.35,.4,.45,.5,.60,.69]:
   z=stress(T,.875,hi-lo,a+.0475-r+span/2)
   outer=stress(T,.875,hi-lo,a+.0475-r+span+.01)
   shoulder=T/area(d,hi-lo,name=='tip')
   pb=T/span/(hi-lo)
   sweep.append(dict(style=s,name=name,span=span,midVM=z,outerVM=outer,pin=shoulder,back=pb,quarter=4*pb,backFractionToMatch=pb/z))
print('T=',T)
for r in foot:
 if r['style']=='R11'and r['move']==0:print(r)
wr('foot',foot);wr('span',sweep)


