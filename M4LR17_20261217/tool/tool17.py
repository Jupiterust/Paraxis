"""L17 J16T/P exit, W through control. Length mm, seconds, radius coordinates."""
from pathlib import Path
import csv,math
import numpy as np
from thread.flank15 import shape
p=.5; q=1/math.sqrt(3); f=p/16; rho=.010
R=5.510; G=2.340; bmax=2.060; dy=.40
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
    t0=bmax+.02+.01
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
sections=[];motion=[];exits=[];samples=[]
for V,A in [(2,.025),(2.4,.035),(2.4,.020),(2.4,.012),(3,.010)]:
    for D in (10.34,10.4):
        for n in (500,5000,50000):exits.append(test(V,A,D,n,n==50000))
    for rev in [120,300,600]:
        F=rev*p/60
        motion.append(dict(V=V,A=A,rpm=rev,zFeed=F,radialVel=V*F,radialAcc=V*math.pi*F**2/(2*A),
                       radialJerk=V*math.pi**2*F**3/(2*A*A),duration=(dy/V+A)/F,turns=(dy/V+A)/p))
    if V==2.4 and A==.012:
        for z in np.linspace(0,dy/V+A,361):
            samples.append(dict(z=z,deg=z*360/p,R=R-path(z,V,A),tMax=bmax+.030+z))
put('exit',exits);put('sections',sections);put('motion',motion);put('path',samples)
print([(a['bore'],a['A'],round(a['exactMargin'],6))for a in exits if a['grid']==50000])
# conservative 3D clearance for flank surfaces under actual rotation
bars=[]
r0=5.50-5*math.sqrt(3)*p/16
for name,tip,stroke in [('thread',R,dy),('groove',5.585,.50)]:
    for y in (.01,.02,.10,.2,.4,.6,.8):
        x0=tip-stroke-.66-.28*y
        # radial retreat vs edge, accounting for circumferential curvature and helical advance
        fall=.28*y-y*y/(2*x0)
        phase=p*math.atan(y/x0)/(2*math.pi)
        bars.append(dict(name=name,y=y,xlow=x0,fall=fall,phase=phase,
             flankRoom=fall-phase/q if name=='thread' else '',barMin=5.165-(tip-.50),
             barFront=r0-(tip-.50),barOpposite=5.165-(6-(tip-stroke-.50)),
             buried=.66+.28*y-.50-(3-math.sqrt(9-y*y))))
assert min(a['flankRoom']for a in bars if a['name']=='thread')>0
put('body',bars)
# For L15 loaded alignment the internal gap is centered at c. External crest centered at c-d.
# Compare rolled (real) cut with tapered external ceiling over one repeating helical phase.
def remaining(g,W,through,n):
    r,Ri,b,w,e,d=[g[k]for k in ('r','Ri','b','w','R','d')]
    worst=(-1,None,None,None)
    # earliest start of retraction, no dwell. Representative opposite time extreme separate from exit.
    for t in np.linspace(b-max(W,w),b,n+1):
        C=t+np.linspace(-.25,.25,n+1)
        # External crest center is offset by -d, periodic about the local gap.
        v=np.abs((t-C+d+.25)%.5-.25)
        ext=np.minimum(5.15+(b-t)*(e-5.15)/w,np.clip(e-(v-f)/q,g['rb'],e))
        delta=0 if through else path(C-b+.01,2.4,.012)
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
flanks=[];remain=[]
for edge in (0,1,-1):
    g=shape('C',edge)
    a,b,r,Ri,w,e,d,l,h=[g[k]for k in ('a','b','r','Ri','w','R','d','l','h')]
    for name,W,through in [('TP_old',w,False),('TP_long',.215,False),('W',w,True)]:
        first=w-3*p/8
        last=max(b-W+3*p/8,b-W*(5.58-Ri)/(5.58-r)+f)
        start=-.25;end=5.25 if through else b-.01
        assert last>=b-W+3*p/8
        # double-root interval and both taper limits in loaded axial coordinates
        u=np.array([r,e]);dt=q*(u-g['re'])
        front=np.maximum(a+.18*(u-5.15)/(e-5.15),w*(5.51-u)/(5.51-r))
        back=np.minimum(b-w*(u-5.15)/(e-5.15),b-W*(5.58-u)/(5.58-r))
        L=max(l,max(front-dt));U=min(h,min(back-dt))
        assert L==l and U==h
        flanks.append(dict(name=name,edge=edge,W=W,first=first,last=last,entryRoom=first-start,
             endRoom=end-last,extOld=a+w-7*p/16,extNeed=a+.18-7*p/16,extRoom=a+.18-7*p/16-.125-.01,
             shoulder=.125+g['s']-g['X']-.04,extEnd=b-w+7*p/16,
             rootFront=l+d-11*p/16,rootBack=b-h-d-3*p/16,
             frontWork=min(l+dt-front),rearWork=min(back-h-dt),L=L,U=U,turns=(U-L)/p,
             area=math.pi*(e*e-r*r)*(U-L)/p))
        for n in (180,720,1440):
            remain.append(dict(name=name,edge=edge,W=W,**remaining(g,W,through,n)))
put('flanks',flanks);put('residual',remain)
print([a for a in remain if a['grid']==1440])
roots=[]
for edge in (0,1,-1):
    g=shape('C',edge)
    a,b,r,Ri,w,e,d,l,h,rb=[g[k]for k in ('a','b','r','Ri','w','R','d','l','h','rb')]
    inner=w*(5.51-Ri)/(5.51-r)
    front=.18*(rb-5.15)/(e-5.15)
    rear=w*(rb-5.15)/(e-5.15)
    for roll in [0,rho]:
        lo=max(l,inner+11*p/16-d+roll*q,a+front+p/6)
        hi=min(h,b-rear-2*p/3,b-.215*(5.58-Ri)/(5.58-r)-d-3*p/16-roll*q)
        roots.append(dict(edge=edge,roll=roll,inner=inner,front=front,rear=rear,L=lo,U=hi,
                        length=hi-lo,turns=(hi-lo)/p,area=math.pi*(e**2-r**2)*(hi-lo)/p))
put('roots',roots)
