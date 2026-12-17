from beam14 import *
from joint12 import table
from scipy.integrate import quad
rows=[];zones=[]
for k in [1e4,5e4,2e5]:
 for n in [32,64]:
  for tilt in [0,.001,.004]:rows.append(solve(K=k,n=n,tilt=tilt,trace=zones))
write('catch',rows);write('zones',zones)
def source(p):
 t=next(a for a in table('hub/j14')if a['tag']=='RS'and a['key']=='LC'and a['P0']==str(p))
 return .5*p*float(t['delta'])
d=[]
for k in [1e4,5e4,2e5]:
 stat=solve(K=k)
 for gap in [.015,.035,.055]:
  for p0,q in [(0,0),(500,.1),(2000,.1),(4000,.1),(2000,1.)]:
   e=source(p0)*q
   # Linear at zero imposed tilt, constant active set. Energy in N mm.
   j=(1+sqrt(1+2*(gap+e/F)/(stat['withdraw']-.035)))
   a=solve(K=k,P=F*j)
   err=a['U']-F*(gap+a['withdraw']-.035)-e
   assert abs(err)<1.e-6
   d.append(dict(K=k,gap=gap,pre=p0,q=q,extra=e,peak=F*j,bend=a['bend'],peakS=a['pS'],peakC=a['pC'],balance=err))
write('shock',d)
for t in rows:
 if t['K']==5e4 and t['n']==32:print(t['tilt'],t['bend'],t['pS'],t['pC'])
for t in d:
 if t['K']==5e4 and t['gap']==.035:print(t)
# Stop and cross-bore independent tolerance bounds
r=[]
for eps in [0,.005,.01,.02]:
 a=(.65+eps)/2;u=(.36-eps)/2;v=(.40-eps)/2
 hole=sqrt(a*a-v*v)-u
 fit=(.65-eps)/2-hypot((.36+eps)/2,(.4+eps)/2)
 room=(8.25-eps)-(.36+eps)/2-(7.97+eps)
 travel=(8.25+eps)-u-(7.97-eps)+hole
 # Same center, do not independently stack x against itself.
 margin=(7.97-eps)-(7.5+eps)+u-hole-a
 r.append(dict(eps=eps,passage=fit,seat=room,stroke=travel,margin=margin,
  counterGap=(1.9-eps)/2-(1.6+eps)/2,stopLand=(2.52-eps)/2-(1.9+eps)/2,
  shaftNet=pi*(5.15**2-3.5**2)-4*quad(lambda y:sqrt(5.15**2-y*y)-sqrt(3.5**2-y*y),0,.815)[0]))
print(r);write('tip',r)


