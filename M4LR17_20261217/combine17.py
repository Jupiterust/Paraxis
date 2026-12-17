from audit17 import *
from math import asin, degrees, tan,pi,sqrt
a=read('cases17')+read('bias')
d=max(N(t,'drift')+6400*tan(N(t,'theta')) for t in a)
b=6+2350*tan(max(N(t,'theta')for t in a))
p=max(N(t,'P')for t in a)
U=max(N(t,'U0')for t in read('clip'))
ref=next(t for t in read('lock/catch')if N(t,'kRatio')==1)
F=N(read('lock/catch')[0],'P_N')
g=(100+d)/1000
print(d,b,p,g,U)
out=[]
for c in [4,5,6,7,8,10]:
 # independent half tolerances c on widths and tangential positions, both members
 for half in [25,30,35,40,45,50]:
  i=half-3*c;o=i-b
  align=degrees(asin(i/5155)+asin(o/6220)) if min(i,o)>0 else None
  stop=degrees(asin((half+3*c+.1)/4950)+asin((half+3*c+.1)/6100))
  out.append(dict(tol=c,half=half,inner=i,outer=o,align=align,stop=stop,phaseAt1p1=1.10-stop,offsetAt0p1=stop+.1))
  if half==30:print(out[-1])
write('fitEnvelope',out)
fl=[]
for T in [p*.5/(2*pi),500,1000]:
 for name,r,w,h in [('key',4.8,sqrt(5.15**2-.78**2)-4.8-.05,.49-(g-.04)),('W',5.55,.60,.54-g),('B',5.80,.35,.54-g)]:
  fl.append(dict(part=name,T=T,r=r,w=w,h=h,mean=T/(r*w*h)))
write('forceEnvelope',fl);print(fl[:3])
s=[]
for ratio in [.25,1,4]:
 for eta in [0,.05]:
  k=ratio*N(ref,'k_N_mm')
  peak=F+sqrt(F*F+2*k*(F*g+U*eta))
  s.append(dict(ratio=ratio,frac=eta,F=peak,U0=U,g=g,lip=peak/N(ref,'bear_mm2'),quarter=4*peak/N(ref,'bear_mm2')))
write('lipEnvelope',s);print(s[3],s[5])

# paired functional gauge. min/max include form and metrology. External centre offset b is separate.
out=[]
for lower,upper in [(15,45),(20,40),(22,38),(25,35)]:
 for err in [.10,.15,.20]:
  for radius in [b,b+5,b+10]:
   room=lower-radius-6220*math.sin(math.radians(err))-.1
   stop=degrees(asin((upper+.1)/4950)+asin((upper+.1)/6100))+err
   out.append(dict(lo=lower,hi=upper,totalOffset=radius,phase=err,room=room,stop=stop,retreat=stop*500/360))
write('paired',out)
print(out[18])
