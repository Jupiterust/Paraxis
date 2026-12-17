"""J3 backup pin. N, mm, MPa. No change to CAD or upstream loads."""
from pathlib import Path
from math import pi, sqrt, asin, tan, cos, degrees, radians, hypot
from scipy.optimize import brentq
import numpy as np
import hashlib,csv
from functools import lru_cache
assert __debug__
root=Path('E:/Paraxis')
def read(rev,key):
    base=root/f'M4LR{rev}_20261217'
    sha={p:h for h,p in (s.split('  ',1)for s in (base/'SHA256.txt').read_text().splitlines())}
    assert hashlib.sha256((base/key).read_bytes()).hexdigest().upper()==sha[key]
    with (base/key).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def write(key,rows):
    with Path(key+'.csv').open('w',newline='',encoding='utf-8-sig')as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader();w.writerows(rows)
    print(key,len(rows))
old=read(11,'pins.csv')
r=read(10,'hub/ring10.csv')
def demand(t):return float(t['ring'])+float(t['washer'])
F=max(map(demand,r))
assert len(r)==7904 and F==float(old[0]['F'])
spec={'J11P':(1.32,1.2),'J12':(1.60,1.60),'D18':(1.80,1.60)}
def loads():
    z=[]
    for tag in sorted({v['tag']for v in r}):
        q=[v for v in r if v['tag']==tag]
        t=max(q,key=demand)
        z.append(dict(tag=tag,rows=len(q),ix=t['ix'],mirror=t['mirror'],name=t['name'],ring=t['ring'],washer=t['washer'],maxDemand=demand(t),washerPeak=max(float(a['washer'])for a in q)))
    write('loads12',z)
    print(max(z,key=lambda t:t['maxDemand']))
    z=[]
    for key,(d,e)in spec.items():
        for frac in (.5,.75,1.):
            for arm in (1.805,3.6):
                q=frac*F
                b=32*q*arm/(pi*d**3)
                if key=='J11P'and frac!=.75:
                    ref=next(x for x in old if x['style']=='P'and float(x['planes'])==1/frac and abs(float(x['e'])-arm)<1e-9)
                    assert abs(b-float(ref['bend']))<1e-8
                z.append(dict(key=key,d=d,F=F,share=frac,arm=arm,bend=b,shearMean=4*q/(pi*d*d),unbalancedCouple=(2*frac-1)*F*arm))
    write('legacy',z)

@lru_cache(None)
def geometry(d,n):
    # Point resultants on the pin. Flexibility relative to a free choice of rigid displacement and slope.
    x=[];w=[];cap=[]
    for a,b,c in [(-7.6,-5.51,1),(-5.5,-4,0),(4,5.5,0),(5.51,7.6,1)]:
        x.extend(a+(np.arange(n)+.5)*(b-a)/n)
        w.extend([(b-a)/n]*n);cap.extend([c]*n)
    x,w,cap=map(np.array,(x,w,cap))
    E=210000.;G=E/2.6;k=.9
    A=pi*d**2/4;I=A*d*d/16
    # Integral from left end to min(xi,xj), product of moment arms, plus shear.
    u=x+7.6
    l=np.minimum.outer(u,u)
    B=(l**3/3+abs(u[:,None]-u)*l*l/2)/(E*I)+l/(k*G*A)
    return x,w,cap,B,np.c_[np.ones(len(x)),x,cap]
def solve(d=1.60,n=32,K=50000.,tilt=0.,P=F,trace=None):
    x,w,c,B,H=geometry(d,n)
    # f = axial force on pin (+ outward). Simultaneous equilibrium and bilinear clearance law.
    C=B+np.diag(1/(K*w))
    g=.015+.005*c
    t=tilt*c*x
    s=2*c-1
    last=s*.5*P/n
    rhs=np.array([0.,0.,P])
    for it in range(500):
        mask=s!=0
        A=H[mask];D=C[np.ix_(mask,mask)]
        sol=np.linalg.solve(np.block([[D,-A],[A.T,np.zeros((3,3))]]),np.r_[(t-s*g)[mask],rhs])
        f=np.zeros(len(x));f[mask]=sol[:-3]
        u=sol[-3:]
        # Redistribute over contact zones, exclude tensile contact.
        if np.min(s*f)<-1e-8:
            hit=np.where(s*f<-1e-8)[0]
            alpha=last[hit]/(last[hit]-f[hit])
            i=hit[alpha.argmin()]
            last+=max(0.,min(alpha))*(f-last)
            last[i]=0
            s[i]=0
            continue
        last=f
        e=t+H@u-C@f
        violation=(abs(e)-g)*(~mask)
        if violation.max()<1e-10:break
        j=violation.argmax()
        s[j]=np.sign(e[j])
    else:raise RuntimeError((d,n,K,tilt,P))
    defect=max(abs(H.T@f-rhs))
    err=max(abs(f-K*w*np.sign(t+H@u-B@f)*np.maximum(abs(t+H@u-B@f)-g,0)))
    assert defect<1e-7 and err<1e-6
    V=f.cumsum();M=x*V-(x*f).cumsum()
    p=f/(w*d)
    if trace is not None:
        for j in range(len(x)):
            trace.append(dict(d=d,n=n,K=K,tilt=tilt,P=P,x=x[j],zone='cap'if c[j]else 'shaft',width=w[j],f=f[j],p=p[j],V=V[j],M=M[j]))
    return dict(d=d,n=n,K=K,tilt=tilt,P=P,withdraw=u[2],capMoment=(c*x)@f,
        capL=f[:n].sum(),shaftL=-f[n:2*n].sum(),shaftR=-f[2*n:3*n].sum(),capR=f[3*n:].sum(),
        shaftReversed=np.maximum(f[n:3*n],0).sum(),capReversed=np.maximum(-c*f,0).sum(),
        Mmax=max(abs(M)),xM=x[abs(M).argmax()],Vmax=max(abs(V)),
        bend=32*max(abs(M))/(pi*d**3),tauPeak=16*max(abs(V))/(3*pi*d*d),
        pS=max(abs((1-c)*p)),pC=max(abs(c*p)),U=.5*f@C@f,eq=defect,contactErr=err)
def beam():
    rows=[];trace=[]
    for d in (1.32,1.60,1.80):
        for K in (10000.,50000.,200000.):
            for tilt in (0.,.001,.002,.004):
                rows.append(solve(d,K=K,tilt=tilt,trace=trace))
    for n in (8,16,64):
        for tilt in (0.,.002,.004):
            rows.append(solve(n=n,tilt=tilt))
    write('beam',rows);write('zones',trace)
    impacts=[]
    for K in (10000.,50000.,200000.):
        for gap in (0.,.015,.035,.055):
            def residual(P):
                a=solve(K=K,P=P)
                return a['U']-F*(gap+a['withdraw']-.035)
            P=brentq(residual,F,50*F)
            a=solve(K=K,P=P)
            impacts.append(dict(gap=gap,K=K,P=P,factor=P/F,travel=gap+a['withdraw']-.035,bend=a['bend'],U=a['U'],residual=residual(P)))
    write('impact',impacts)
if __name__=='__main__':
    loads();beam()
