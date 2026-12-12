"""Synthetic fixture and independent differential of the circle construction."""
from types import SimpleNamespace
import math
import numpy as np
from analytic_state import Design, spherical_ray

DESIGN = Design(.292,.211,.452,.331,.43,.47,(.076,.033),1.)
GROUPS = ((58.,48.),(67.,47.))
PHASE = [-1.11, .99]


def fixture(planar=False):
    z = np.pi/2
    q = np.array([[[-.69,z],[.74,z]],[[-.56,z],[.66,z]]])
    if not planar:
        q[:,:,1] += [[-.13,.08],[.12,-.14]]
    a=.0 if planar else .37
    R = np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])
    O = np.array([[0.,-.103,.57],[0.,.103,.57]])
    out,normals=[],[]
    d=DESIGN
    for o,(a,b) in zip(O,q):
        C=o+d.oc*(R@spherical_ray(a)[0]);D=o+d.od*(R@spherical_ray(b)[0])
        n=np.cross(C-o,D-o)
        n/=np.linalg.norm(n)
        n*=1 if (R.T@n)[1]<0 else -1
        vec=D-C;L=np.linalg.norm(vec);u=vec/L
        r=d.ce*d.fraction
        s=(r*r-d.dp*d.dp+L*L)/(2*L)
        P=C+s*u+d.branch*math.sqrt(r*r-s*s)*np.cross(n,u)
        E=C+(P-C)/d.fraction;ex=(E-C)/d.ce
        W=C+d.wheel_ratio*(E-C)
        A=C+d.caster[0]*ex+d.caster[1]*np.cross(n,ex)
        out.append([C,D,P,E,W,A]);normals.append(n)
    points=np.asarray(out)
    return dict(q=q[None],world_R=R[None],hip=O[None],points=points[None],
                norm=np.asarray(normals)[None],feet=points[None,:,3].copy(),
                com=np.array([[.01,0.,.4]]),w=points[None,:,4].copy(),
                a=points[None,:,5].copy(),error=np.zeros((1,6)))


def circle_differential(d,q,p,o,n,R):
    """Use the derivative of an explicit circle profile rather than the
    implicit 3x3 solve of the repair. Generator columns use axis-cross."""
    C,D,P,E,W,A=p
    lines=[C-o,D-o]
    U=D-C;L=np.linalg.norm(U);u=U/L
    f=d.fraction*d.ce
    delta=f*f-d.dp*d.dp
    s=.5*(L+delta/L)
    h=math.sqrt(f*f-s*s)
    jp=[];wa=[]
    for col in range(4):
        idx,coord=divmod(col,2)
        phi=q[idx,0]
        ax=[0.,-1.,0.] if coord==0 else [-math.cos(phi),0.,-math.sin(phi)]
        vec=np.cross(R@ax,lines[idx])
        c,b=(vec,np.zeros(3)) if idx==0 else (np.zeros(3),vec)
        raw=np.cross(lines[0],lines[1]);sg=np.sign(raw@n)
        dn=sg*(np.cross(c,lines[1])+np.cross(lines[0],b))/np.linalg.norm(raw)
        dn-=n*(n@dn)
        dL=u@(b-c)
        du=(b-c-dL*u)/L
        ds=.5*(1.-delta/(L*L))*dL
        dh=-s*ds/h
        jP=c+ds*u+s*du+d.branch*(dh*np.cross(n,u)+h*(np.cross(dn,u)+np.cross(n,du)))
        je=c+(jP-c)/d.fraction
        ray=(E-C)/d.ce
        dre=(je-c)/d.ce
        y=-n
        dy=-dn
        Q=np.column_stack((ray,y,np.cross(ray,y)))
        Qd=np.column_stack((dre,dy,np.cross(dre,y)+np.cross(ray,dy)))
        G=Qd@Q.T
        wa.append([G[2,1],G[0,2],G[1,0]])
        jW=c+d.wheel_ratio*(je-c)
        jA=c+d.caster[0]*dre+d.caster[1]*(np.cross(dn,ray)+np.cross(n,dre))
        jp.append([c,b,jP,je,jW,jA])
    return np.moveaxis(np.asarray(jp),0,-1),np.asarray(wa).T


def design_like():
    d=DESIGN
    return SimpleNamespace(lengths=[d.oc,d.od,d.ce,d.dp],row=[0.,0.,0.,0.,d.fraction],
                           wheel_ratio=d.wheel_ratio,caster_offset=d.caster,branch=d.branch,
                           radius=.071,aux_radius=.031)
