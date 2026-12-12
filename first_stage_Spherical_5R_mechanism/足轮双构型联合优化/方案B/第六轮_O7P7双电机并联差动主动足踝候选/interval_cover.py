"""Outward-rounded enclosures for one ankle angular box."""
from mpmath import iv
import numpy as np

def box_evaluate(g,limits):
    # Each float model constant is enclosed as its exact binary rational.
    iv.dps=32
    V=iv.mpf
    def vec(x): return [V(float(a)) for a in x]
    def add(a,b):return [x+y for x,y in zip(a,b)]
    def sub(a,b):return [x-y for x,y in zip(a,b)]
    def mul(s,a):return [s*x for x in a]
    def dot(a,b):return sum((x*y for x,y in zip(a,b)),V(0))
    def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    def norm2(a):return sum((x**2 for x in a),V(0))
    def enclosure(a):
        return [float(np.nextafter(float(a.a),-np.inf)),float(np.nextafter(float(a.b),np.inf))]
    def lower(a):return float(a.a)
    p=V([float(x) for x in limits[0]])
    sign=1 if g["side"]=="L" else -1
    r=sign*V([float(x) for x in limits[1]])
    ca,sa,cb,sb=iv.cos(p),iv.sin(p),iv.cos(r),iv.sin(r)
    ez=vec([0.,0.,.014])
    def RX(v):return [v[0],cb*v[1]+sb*v[2],-sb*v[1]+cb*v[2]]
    def RY(v):return [ca*v[0]-sa*v[2],v[1],sa*v[0]+ca*v[2]]
    ey=vec([0.,1.,0.])
    rho2=V(g["rho_m"])**2
    AA=[]; BB=[]; discs=[]
    regular=True
    for i in range(2):
        R=RX(sub(vec(g["sole_points"][i]),ez))
        t=RY(add(R,ez))
        d=sub(t,vec(g["o"][i]))
        U=dot(d,vec(g["e"][i]))
        W=dot(d,vec(g["v"][i]))
        length=V(float(g["L"][i]))
        K=(norm2(d)+rho2-length**2)/2
        amp=U**2+W**2
        disc=amp-K**2
        discs.append(enclosure(disc))
        if min(lower(disc),lower(amp))<=0.:
            regular=False
            continue
        signB=int(g["branch"][i])
        root=iv.sqrt(disc)
        BB.append(root/length)
        cos=(U*K+signB*W*root)/amp
        sin=(W*K-signB*U*root)/amp
        # cos/sin remain in [-1,1]; intersect broad dependency intervals.
        cos=V([max(-1.,enclosure(cos)[0]),min(1.,enclosure(cos)[1])])
        sin=V([max(-1.,enclosure(sin)[0]),min(1.,enclosure(sin)[1])])
        rho=add(mul(cos,vec(g["e"][i])),mul(sin,vec(g["v"][i])))
        n=mul(1/length,sub(d,rho))
        AA.append([dot(n,cross(mul(-1,ey),t)),
                   dot(n,cross(RY(vec([-sign,0.,0.])),RY(R)))])
    out=dict(disc_intervals_m4=discs,rigorous_regular=False,
             statement="名义纯运动学；区间端点向外扩一浮点，空间和实物承载另证")
    if not regular:
        return out
    det=AA[0][0]*AA[1][1]-AA[0][1]*AA[1][0]
    deta=enclosure(det)
    out.update(det_A_interval_m2=deta,absB_intervals_m_rad=[enclosure(x) for x in BB])
    if not (deta[0]>0 or deta[1]<0):
        return out
    frob=iv.sqrt(norm2(AA[0])+norm2(AA[1]))
    bound=abs(det)/frob
    out.update(rigorous_regular=True,sigma_minA_lower_m_rad=enclosure(bound)[0],
               smallest_B_lower_m_rad=min(enclosure(x)[0] for x in BB),
               largest_J_upper_rad_rad=enclosure(frob/min(BB,key=lambda x:float(x.a)).a)[1])
    return out

