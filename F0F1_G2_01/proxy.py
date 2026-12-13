"""G2 continuous centreline proxy. SI units, Arb outward interval inputs.
For each segment pair the capsule contains its entire finite cylinder (holes
filled). A single separating direction d works for all parameters in the
box if all four endpoint differences project farther than r*|d|. Bilinear
interpolation then proves this on [0,1]^2, including all 1025 samples.
Midpoint floats only propose d. Every inequality is rechecked with Arb.
No claim about material surfaces, bearing limits or CAD.
"""
import math
from flint import arb as A, ctx

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def scale(x,c):return tuple(a*c for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def vec(x):return tuple(A(float(a),1e-12) for a in x)
def low(x):
    if not x.is_finite():raise ValueError("nonfinite proxy")
    return math.nextafter(float(x.lower()),-math.inf)
def candidates(a,b,c,d):
    a,b,c,d=([float(v.mid()) for v in pt] for pt in (a,b,c,d))
    u,v=sub(b,a),sub(d,c)
    yield tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))
    for x,y,z in ((a,c,v),(b,c,v),(c,a,u),(d,a,u)):
        q=sub(x,y)
        den=dot(z,z)
        if den:
            yield sub(q,scale(z,min(1.,max(0.,dot(q,z)/den))))

def capsule(a,b,c,d,r,tag):
    # Cheap axis-aligned separators, with no midpoint decision accepted.
    for i in (1,0,2):
        h=max(min(a[i].lower(),b[i].lower())-max(c[i].upper(),d[i].upper()),
              min(c[i].lower(),d[i].lower())-max(a[i].upper(),b[i].upper()))-r
        if h>A('0.0001'):return h
    for v in candidates(a,b,c,d):
        v=tuple(A(t) for t in v)
        norm=dot(v,v).sqrt()
        if not norm>0:continue
        projections=[dot(sub(x,y),v) for x in (a,b) for y in (c,d)]
        for sign in (1,-1):
            h=min((sign*p).lower() for p in projections)/norm-r
            if h>A('1e-8'):return h
    raise ValueError('proxy capsule '+tag)

def placement(d):
    # Inverse of legacy coordinates(q,side); u[4] already world roll.
    r,p=d['u'][4:6]
    cr,sr,cp,sp=r.cos(),r.sin(),p.cos(),p.sin()
    def K(x):
        u,v,w=x
        t=cp*w-sp*u
        return cp*u+sp*w,cr*v-sr*t,sr*v+cr*t
    E=d['xyz'][3]
    def world(x):return add(E,K(x))
    # transpose of roll and pitch acting on comp, pivot (0,0,14mm).
    board_top=E[2]-A('.014')*(1-cr)-A('.042')
    return K,world,board_top

def rails(g):
    if len(g['rail'])!=8:raise ValueError('rail source')
    for tag,pos,axis,l,h,r,_ in g['rail']:
        p,v=vec(pos),vec(axis)
        yield tag,add(p,scale(v,A(float(l),1e-12))),add(p,scale(v,A(float(h),1e-12))),A(float(r),1e-12)

def prove(z,W,T,B,k,lo,hi,Ds,As):
    if ctx.prec<192:raise ValueError('proxy precision')
    G=[z['seeds'][s] for s in 'LR']
    F=[placement(d) for d in Ds]
    report={}
    for i,side in enumerate('LR'):
        g=G[i]; peer=G[1-i]
        if g['aw']!=[0,1,0] or len(g['stock']['carrier'])!=2:raise ValueError('proxy shape')
        K,world,top=F[i]
        nK,nworld,ntop=F[1-i]
        X=Ds[i]['xyz']; Y=Ds[1-i]['xyz']
        local=list(rails(g))
        other=[('adj.'+tag,nworld(c),nworld(d),r) for tag,c,d,r in rails(peer)]
        other.extend([('DP',X[1],X[2],A('.007')),('OC',X[0],Ds[i]['O'],A('.006')),
                      ('OD',X[1],Ds[i]['O'],A('.006')),('adj.DP',Y[1],Y[2],A('.007'))])
        ny=nK(vec(peer['aw']))
        for j,tag,h,r in ((4,'W','.01825','.083508'),(5,'A','.020','.064166')):
            v=scale(ny,A(h))
            other.append(('adj.'+tag,sub(Y[j],v),add(Y[j],v),A(r)))
        margins={}
        def require(tag,x):
            # Extra 10 nm deduction after all interval operations.
            gap=low(1000*(x-A('1e-8')))
            if gap<=0:raise ValueError('proxy '+side+' '+tag)
            margins[tag]=min(margins.get(tag,math.inf),gap)
        for m in range(2):
            o=vec(g['o'][m])
            pin,eye=As[i]['pins'][m],As[i]['eyes'][m]
            orient=o[1]-vec(g['center'])[1]
            if not abs(orient)>0:raise ValueError('axis sign')
            sign=1 if orient>0 else -1
            for a,b in ((o,pin),(pin,eye)):
                P,Q=world(a),world(b)
                for x,y in ((a,P),(b,Q)):
                    for tag,h in (('W','.01825'),('A','.020')):
                        require(tag,sign*(x[1]-vec(g['neutral_joints'][tag])[1])-A(h))
                    for n,box in enumerate(g['stock']['carrier']):
                        # Ry(p) keeps y; the I box y half-width is box[-2]/2.
                        require('I'+str(n+1),sign*(x[1]-A(box[3])/1000)-A(box[-2])/2000)
                    require('board',y[2]-top)
                    require('adj.board',y[2]-ntop)
                    require('ground',y[2])
                for tag,c,d,r in local:
                    require('CPE',capsule(a,b,c,d,r,tag))
                for tag,c,d,r in other:
                    require('adj.CPE' if tag.startswith('adj.CPE') else tag,capsule(P,Q,c,d,r,tag))
        report[side]=dict(min_side_mm=margins['W'],axis_separation_mm=min(margins.values()),lower_mm=margins)
    return report
