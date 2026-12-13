"""J: exact-model load transport using S interval dynamics. SI, arbitrary world wrench."""
from pathlib import Path
import math
import numpy as np
from flint import arb as A, ctx
import mass, torque, rod
from mass import balls, cross, check, rot

# Avoid silently selecting a homonymous module from a different stage.
for module in (mass, torque, rod):
    check(Path(module.__file__).resolve().parent ==
          Path(__file__).resolve().parents[1]/'F0F1_S_01', 'wrong S module')


def low(x):
    v=math.nextafter(float(A(x).lower()),-math.inf)
    check(math.isfinite(v),'nonfinite')
    return v


def pair(x):
    return [0.,0.] if x==0 else [low(x),-low(-x)]


def vec(v):
    return list(map(pair,v))


def as3(a):
    b=np.asarray([A(x) for x in a],object)
    check(b.shape==(3,) and all(x.is_finite() for x in b),'force or moment')
    return b


def supports(i, data, F, ME, loads, tau):
    """N16 E-computational components. Internal balance exact by identities in wrench.md."""
    g=mass.context['seeds']['LR'[i]]
    R=data['R']
    y=R.T@F
    m=R.T@ME
    z=R[2,:]*(-A('9.81'))
    r,p=data['u'][4:]
    Py=rot(-p,1)
    X,Y,Z=balls(np.eye(3))
    h=Z*A('.014')
    H=Py@h
    bridge=balls(g['F'],2e-14)
    fixed={'驱动1','驱动2','支承桥','夹具'}
    parts={a['name'][2:]:a for a in data['foot']}
    check(fixed.issubset(parts),'missing attachment')
    zero=balls([0,0,0])
    fe=y.copy()
    me=m.copy()
    ff=zero.copy()
    mf=zero.copy()
    fi=zero.copy()
    mi=zero.copy()
    restf=zero.copy()
    restm=zero.copy()
    details=[]
    for j,lam in enumerate(loads):
        o=balls(g['o'][j],2e-14)
        axis=balls(g['physical_outward'][j])
        crank=parts['曲柄'+str(j+1)]
        bar=parts['长杆'+str(j+1)]
        c=2*(crank['local']-o)
        U=o+c
        V=Py@(rot(-r,0)@(balls(g['sole_points'][j],1e-16)-h)+h)
        d=V-U
        n=d/(d@d).sqrt()
        w=z*bar['m']
        a=w/2-lam*n
        b=w/2+lam*n
        fo=a+z*crank['m']
        mo=cross(c,a+z*(crank['m']/2))
        radial=fo-axis*(axis@fo)
        far=(cross(axis,mo)+radial*A('.012'))/A('.018')
        near=-fo-far
        hold=tau[j]*axis
        def residual(v):
            check(all(x.contains(0) for x in v),'reaction residual')
        residual(w-a-b)
        residual(cross(d,w/2-b))
        residual(fo+near+far)
        residual(mo+cross(axis,near*A('.012')+far*A('.030'))+hold)
        ff+=fo
        mf+=mo+cross(o-bridge,fo)
        fe+=b
        me+=cross(V,b)
        details.append(dict(O_m=vec(o),U_m=vec(U),V_m=vec(V),
                 rod_force_on_rod_U_N=vec(-a),rod_force_on_rod_V_N=vec(-b),
                 O_on_support=vec([*fo,*mo]),near_N=vec(near),far_N=vec(far),
                 holding_Nm=vec(hold),axial_N=pair(axis@fo)))
    for key,part in parts.items():
        w=z*part['m']
        q=cross(part['local'],w)
        if key in fixed:
            check(part['host']=='CPE','bridge attachment')
            ff+=w
            mf+=q-cross(bridge,w)
        elif part['host'] in ('S','I'):
            fe+=w
            me+=q
            if part['host']=='I':
                fi+=w
                mi+=q
        elif part['host']=='CPE':
            restf+=w
            restm+=q
        else:
            check(part['host'] in ('曲柄','长杆'),'unmapped host')
        y+=w
        m+=q
    fr=fe-fi
    mr=me-mi-cross(H,fr)
    residual(fe+ff+restf-y)
    residual(me+mf+cross(bridge,ff)+restm-m)
    residual([me[1],(Py@X)@mr])
    return dict(frame='E computational',outputs=details,F_m=vec(bridge),
                F_on_CPE=vec([*ff,*mf]),E_on_CPE=vec([*fe,*me]),
                roll_center_m=vec(H),roll_S_on_I=vec([*fr,*mr]),
                yaw_on_CPE_Nm=pair(me[2]),passive_roll_pitch_Nm=[[0,0],[0,0]],
                residual_source='algebraic identities in wrench.md; interval consistency checked')


def evaluate(row,right_force,right_moment_world,t='0.000001',left_force=None,left_moment_world=None):
    """Full stance at exact model root. F_R, M_R about world origin in N, Nm.
    All tangential, yaw and normal components retained. This function checks
    capacities; establishing the assumed total wrench from grid data is external.
    """
    check(ctx.prec>=128,'precision')
    t=A(t)
    check(t>=A('2e-7') and t<=1,'capacity variable')
    guard=A('.00001')
    sides=[mass.side(row,i) for i in (0,1)]
    first=mass.total(*sides)
    up=balls([0,0,1])*A('9.81')
    force=as3(right_force)
    moment=as3(right_moment_world)
    total_F=up*15
    total_M=cross(first,up)
    check((left_force is None)==(left_moment_world is None),'left wrench')
    actual=left_force is not None
    lf=as3(left_force) if actual else total_F-force
    lm=as3(left_moment_world) if actual else total_M-moment
    legs=[]
    for i,data in enumerate(sides):
        F=force if i else lf
        M=moment if i else lm
        q=torque.evaluate(row,i,data)
        E=q['E']
        ME=M-cross(E,F)
        g=q['gravity']
        leg=-(g[:4]+q['dec']@(q['velocity'].T@F+q['omega'].T@ME))
        R=data['R']
        p=data['u'][5]
        H=(R@rot(-p,1)[:,2])*A('.014')
        qa=np.array([-R[:,1]@ME,-(1-2*i)*(ME-cross(H,F))[0]],object)
        ankle=-(g[4:]+q['ankle']@qa)
        alt,loads=rod.prove(i,data,F,ME)
        check(all(x.overlaps(y) for x,y in zip(ankle,alt,strict=True)),'rod vs virtual work')
        tau=[*leg,*ankle]
        cap=[A('11.16')]*4+[A(10)]*2
        margin=[c-abs(x)-guard for x,c in zip(tau,cap,strict=True)]
        work=[m-t*c for m,c in zip(margin,cap,strict=True)]
        check(all(m>0 for m in work) and all(abs(x)+guard<A(10)*(1-t) for x in alt),'torque capacity')
        support=supports(i,data,F,ME,loads,alt)
        legs.append(dict(F_N=vec(F),M_world_Nm=vec(M),M_E_Nm=vec(ME),hinge_m=vec(E),
                         gravity_external_Nm=vec(g),tau_Nm=vec(tau),margin_Nm=list(map(low,margin)),
                         work_Nm=list(map(low,work)),rod_effort_Nm=vec(alt),rod_load_N=vec(loads),
                         support=support))
    return dict(first_kgm=vec(first),target_ground=vec([*total_F,*total_M]),t=pair(t),
                left_explicit=actual,ground_residual=vec([*(lf+force-total_F),*(lm+moment-total_M)]),
                legs=legs,min_work_Nm=min(min(x['work_Nm']) for x in legs))


def lm2(row,points):
    """World point positions Nx3, output (F1 motor_map sign coefficients Nx3, gravity)."""
    data=mass.side(row,0)
    q=torque.evaluate(row,0,data)
    linear=q['velocity']@q['dec'][1]
    spin=q['omega']@q['dec'][1]
    return np.stack([linear+cross(spin,as3(p)-q['E']) for p in points]),q['gravity'][1]
