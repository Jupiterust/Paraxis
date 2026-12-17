"""L17 J16T/P exit, W through control. Length mm, seconds, radius coordinates."""
from pathlib import Path
import csv,math
import numpy as np
from thread.flank15 import shape
p=.5; q=1/math.sqrt(3); f=p/16; rho=.010
R=5.510; G=2.440; bmax=2.060; dy=.40
def put(name,rows):
    with open(Path(__file__).with_name(name+'.csv'),'w',encoding='utf-8-sig',newline='')as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(name,len(rows))
# acceleration and deceleration by raised cosine changes in radial feed
def path(z,V,A):
    z=np.asarray(z);L=dy/V+A
    assert L>=2*A
    y=np.clip(np.minimum(z,L-z),0,L/2)
    ramp=.5*(y-A/np.pi*np.sin(np.pi*y/A))
    D=V*np.where(y<=A,ramp,y-.5*A)
    return np.where(z<=L/2,D,dy-D)
# axial half width of cutter at depth d below tip, corner tangent to flat and flank
def blade(d):
    return np.where(d>=rho/2,f+q*d,f-rho*q+np.sqrt(np.maximum(0,d*(2*rho-d))))
# envelope in a circumferential section. The trailing side y>0 has 0.28 y radial relief.
# subsurface d=0...0.66. Max reach at bore wall when d is largest permitted.
def test(V,A,D,n,trace=False):
    r=D/2-.005
    z=np.linspace(0,dy/V+A,n+1);delta=path(z,V,A)
    t0=bmax+delay+.01
    best=[]
    for y in (0,.02,.1,.2,.4,.6,.8):
        dd=R-delta-.28*y-np.sqrt(r*r-y*y)
        reach=np.where(dd>=0,z+blade(dd),-np.inf)
        k=reach.argmax();limit=reach[k]
        if not np.isfinite(limit):continue
        best.append(dict(bore=D,V=V,A=A,grid=n,y=y,z=z[k],phase_deg=z[k]*360/p,
                         drop=delta[k],d=dd[k],reach=limit,margin=G-t0-.01-limit))
    assert max(best,key=lambda a:a['reach'])['y']==0
    if trace: sections.extend(best)
    # rigorous upper via ideal flank and stationary point on first ramp;
    # end ramp starts beyond the guide clearance, or use full slope bound on sampled segment.
    assert dy-.5*V*A>R-r
    u=math.acos(1-2/(V*q))/math.pi*A if V*q>1 else np.nan
    upper=u+f+q*(R-r-path(u,V,A))
    assert 0<u<A and R-r-path(u,V,A)>rho/2
    assert -1e-12<upper-best[0]['reach']<1e-5
    return dict(**best[0],exactZ=u,exactMargin=G-t0-.01-upper,stroke=dy/V+A,
                ideal16=G-t0-.01-(f+q*(R-r)))
def remaining(g,W,through,n):
    r,Ri,b,w,e,d=[g[k]for k in ('r','Ri','b','w','R','d')]
    worst=(-1,None,None,None)
    # earliest start of retraction, no dwell. Representative opposite time extreme separate from exit.
    for t in np.linspace(b-max(W,w),b,n+1):
        C=t+np.linspace(-.25,.25,n+1)
        # External crest center is offset by -d, periodic about the local gap.
        v=np.abs((t-C+d+.25)%.5-.25)
        ext=np.minimum(5.15+(b-t)*(e-5.15)/w,np.clip(e-(v-f)/q,g['rb'],e))
        delta=0 if through else path(C-b-delay+.01,V,A)
        v=np.abs(t-C)
        dr=np.where(v>=f+rho*q/2,(v-f)/q,
             rho-np.sqrt(np.maximum(0,rho*rho-np.maximum(0,v-f+rho*q)**2)))
        base=np.clip(5.58-(b-t)*(5.58-r)/W,r,5.58)
        hole=np.maximum(base,Ri-delta-dr)
        holeIdeal=np.maximum(base,Ri-dr)
        diff=ext-hole; k=diff.argmax()
        if diff[k]>worst[0]:worst=(diff[k],t,C[k],ext[k]-holeIdeal[k])
    return dict(grid=n,interference=worst[0],t=worst[1],c=worst[2],deg=(worst[2]%p)*360/p,
                samePointIdeal=worst[3])

# delay measured from actual end b, ±0.010 tracking, exit also 0.010 axial side
sections=[]; out=[];cuts=[]
for delay in (.0,.02,.04,.06,.08):
 for V,A in [(2.0,.025),(2.4,.035),(2.4,.020)]:
  r=test(V,A,10.34,50000)
  for rpm in [120,300]:
   fz=rpm*.5/60
   out.append(dict(delay=delay,rpm=rpm,acc=V*math.pi*fz**2/(2*A),**r))
  for edge in (0,1,-1):
   g=shape('C',edge)
   for W in (.215,g['w']):
    for n in ([360,1440] if delay==.04 and A==.035 else [360]):
     cuts.append(dict(delay=delay,V=V,A=A,W=W,edge=edge,**remaining(g,W,False,n)))
put('runout',out);put('stock',cuts)
