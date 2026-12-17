from couple8 import *
import couple8
# Alternative end contact distributions: centered bearing width, symmetric linearly tapered incremental support.
# I0=int weight, I2=int weight*t^2. No change in nominal center or shaft.
@lru_cache(None)
def profile(taper):
 b=7-taper
 x,y=np.polynomial.legendre.leggauss(64)
 t=[];w=[]
 for i,j in ((-7,-b),(-b,0),(0,b),(b,7)):
  if j>i:t.extend((i+j)/2+x*(j-i)/2);w.extend(y*(j-i)/2)
 t=np.array(t);w=np.array(w)
 g=np.minimum(1,(7-abs(t))/taper) if taper>0 else np.ones(len(t))
 I0=14-taper;I2=(7**4-b**4)/(6*taper)if taper else 14**3/12
 assert abs(w@g-I0)<1e-10 and abs(w@(g*t*t)-I2)<1e-10
 return t,w,g,I0,I2
def taperfield(w,taper):
 r=w[:,1:3];d=np.stack([w[:,5],-w[:,4]],axis=1)
 t,q,g,i0,i2=profile(taper)
 u=(r[...,None]/i0+d[...,None]*t/i2)*g
 Q=np.linalg.norm(u,axis=1)@q
 assert abs(u@q-r).max()<1e-8 and abs(u@(q*t)-d).max()<1e-8
 # on outer half, triangle inequality bounds the peak by |R|/I0+(7-b)*|D|/I2 for taper<=3.5
 p=(norm(r)/i0+(7-taper)*norm(d)/i2)/14
 assert np.all(p+1e-6>=np.linalg.norm(u,axis=1).max(-1)/14)
 return p,Q
out=[];source=couple8.matrix
for taper,mu in product([0,1,2],[0,.015,.05]):
 _,_,_,i0,i2=profile(taper)
 pad=np.diag([0,1/i0,1/i0,0,1/i2,1/i2])/80000
 couple8.matrix=lambda k:source(k)+pad
 couple8.line=lambda w:taperfield(w,taper)
 for pose,*_ in poses:
  for m in (0,1):
   y,a,S=case(pose,m,arm='P',mu=mu)
   out.append(dict(taper=taper,mu=mu,pose=pose,mirror=m,I0=i0,I2=i2,**y))
 z=out[-6:]
 print(taper,mu,*[round(max(s[k]for s in z),4)for k in ['E','pressure','N','notch']],sum(s['hit']for s in z),min(s['spare']for s in z))
wr('liner',out)
