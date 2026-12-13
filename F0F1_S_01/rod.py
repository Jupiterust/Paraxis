"""S: physical-space rod equilibrium for N16. No transmission matrix from torque."""
import numpy as np
from flint import arb as A
from mass import context, balls, cross, rot, check


def prove(i, data, F, ME):
    """Input ground resultant world force and moment at world E. Return (tau, load)."""
    check(i in (0,1) and data['side']==i,'rod side')
    g=context['seeds']['LR'[i]]
    R=data['R']
    force=R.T@np.asarray(F,object)
    moment=R.T@np.asarray(ME,object)
    grav=R[2,:]*(-A('9.81'))
    r,p=data['u'][4:]
    X,Y,Z=balls(np.eye(3))
    Py=rot(-p,1)
    roll=Py@X
    h=Z*A('.014')
    pivot=Py@h
    sig=1-2*i

    def effort(f,m):
        return np.array([-m[1],-sig*(roll@(m-cross(pivot,f)))],object)

    external=effort(force,moment)
    for a in data['foot']:
        if a['host'] in ('S','I'):
            w=grav*a['m']
            t=effort(w,cross(a['local'],w))
            if a['host']=='I':
                t[1]=A(0)
            external+=t

    rows=[]
    laws=[]
    parts={a['name']:a for a in data['foot']}
    for j in range(2):
        o=balls(g['o'][j],2e-14)
        axis=balls(g['physical_outward'][j])
        check(all(a==b for a,b in zip(axis,Y*int(g['axis_sign'][j]))),'axis')
        suffix=str(j+1)
        crank=parts['LR'[i]+'_曲柄'+suffix]
        rod=parts['LR'[i]+'_长杆'+suffix]
        arm=2*(crank['local']-o)
        U=o+arm
        V=Py@(rot(-r,0)@(balls(g['sole_points'][j],1e-16)-h)+h)
        check(all(a.overlaps(b) for a,b in zip((U+V)/2,rod['local'])),'rod midpoint')
        d=V-U
        length=(d@d).sqrt()
        check(length>A('.30'),'length')
        n=d/length
        coeff=effort(n,cross(V,n))
        rows.append(coeff)
        half=grav*(rod['m']/2)
        external+=effort(half,cross(V,half))
        laws.append((n,axis,arm,half,grav*crank['m']))

    (a,b),(c,d)=rows
    det=a*d-b*c
    check(abs(det)>A('1e-8'),'rod equilibrium')
    load=np.array([c*external[1]-d*external[0],b*external[0]-a*external[1]],object)/det
    tau=[]
    for lam,(n,axis,arm,half,w) in zip(load,laws,strict=True):
        # Rod-on-pin force, moment on output at O, and physical holding torque.
        onU=half-lam*n
        M=cross(arm,onU+w/2)
        tau.append(-(M@axis))
    check(all(x.is_finite() for x in [*load,*tau]),'rod load or torque')
    return np.array(tau,object),load
