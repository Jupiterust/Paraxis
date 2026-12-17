from joint12 import *
from itertools import product
from math import sqrt,tan,radians,cos,sin
# Worst location of the cross hole relative to local tangent plane when the strip hits a flat washer
# x0 cancels. Strip allowed to slide by maximum clearance inside cross-hole. Outer contact backing taken at R=1.32.
r=[]
for terr,theta in product([0,.005,.01,.02],[0,1,2,3,4,5,6,8,10]):
 b=radians(theta);a=.325+terr/2;h=.2-terr/2;w=.18-terr/2
 sl=sqrt(a*a-h*h)-w
 for contact in [1.32,2.64]:
  depth=(.33-terr)*cos(b)-contact*sin(b)
  margin=depth+w-a-sl
  # Inner bore limits straight unloaded sleeve tilt analytically. Bore slope plus projected diameter.
  fit=(1.67+terr)-(1.60-terr)/cos(b)-(.33-terr)*tan(b)
  # the strip must still fit its through hole when both are manufactured at adverse sizes
  strip=(.65-terr)-np.hypot(.36+terr,.40+terr)
  r.append(dict(tol=terr,theta=theta,span=contact,margin=margin,tiltRoom=fit,stripDiamMargin=strip))
write('tiltG',r)
for u in [0,.005,.01,.02]:
 print(u,[(x['theta'],round(x['margin'],4),round(x['tiltRoom'],4)) for x in r if x['span']==2.64 and x['tol']==u and x['theta'] in (0,1,2,3)])
# Contact on a curved cap can seat below the tangent. Also give registered contact bands
loss=[]
for t in r:
 for w in [.835,1.32]:
  R=7.60
  # extreme transverse backing location, bounded simplification
  recess=R-sqrt(R*R-w*w)
  loss.append({**t,'y':w,'recess':recess,'remaining':t['margin']-recess})
write('recess',loss)

