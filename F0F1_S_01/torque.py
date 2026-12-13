"""S interval velocities and gravity in the F1 mechanics.py external-work convention.

Inputs: accepted G2 leaf row and mass.side(row,i). SI. i=0 L, i=1 R.
Only analytic transforms of certified coordinates; no pose calls or LPs.
"""
from pathlib import Path
import json
import numpy as np
from flint import arb as A, ctx

DES = json.loads((Path(__file__).resolve().parents[1] /
                  'F0F1_resume04/run/G0/context.json').read_bytes())['des']


def require(cond, msg):
    if not cond:
        raise ValueError("torque: "+msg)


def v3(x, y, z):
    return np.array([x, y, z], object)


def cr(a, b):
    return v3(a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def invT(a, b, c, d):
    det = a*d-b*c
    require(abs(det)>A('1e-9'), 'uncertain 2x2 determinant')
    return np.array([[d/det, -c/det], [-b/det, a/det]], object)


def ray(phi, theta, body, length):
    s, c = theta.sin(), theta.cos()
    u, v = phi.sin(), phi.cos()
    return body @ v3(s*u, c, -s*v), \
        length*(body @ v3(s*v, A(0), s*u)), length*(body @ v3(c*u, -s, -c*v))


def evaluate(row, i, data):
    require(ctx.prec>=128 and i in (0,1), 'precision/side')
    oc, od, ce, dp = map(A, DES['lengths'])
    cp = ce*A(DES['row'][4])
    h, k = map(A, DES['caster_offset'])
    C, D, P, E, W, Aux = data['xyz']
    n, R = data['n'], data['world_R']
    q = np.asarray(data['q'], object).reshape(4)
    u, u1, u2 = ray(q[0], q[1], R, oc)
    v, v1, v2 = ray(q[2], q[3], R, od)
    z = v3(A(0), A(0), A(0))
    triple = cr(u,v)@n
    require(abs(triple)>A('1e-6'), 'plane')
    e = (E-C)/ce
    t = cr(n,e)
    b = P-D
    denom = cp*(b@t)
    require(denom*A(DES['side'][2])>A('1e-10'), 'passive branch')
    columns, omega = [], []
    for jc,jd in ((u1,z), (u2,z), (z,v1), (z,v2)):
        # n.u=n.v=0 and n.n=1 determine dn in span(u,v).
        dn = -(cr(v,n)*((n@jc)/oc) + cr(n,u)*((n@jd)/od))/triple
        # e.e=1 and n.e=0 => de=alpha*t-n*(dn.e). b.n=0.
        # dP=jc+cp*de, b.(dP-jd)=0 fixes the in-plane spin.
        alpha = (b@(jd-jc))/denom
        de = alpha*t - n*(dn@e)
        dt = -alpha*e - n*(dn@t)
        om = cr(n,dn)+alpha*n
        jp = jc+cp*de
        je = jc+ce*de
        jw = jc+(je-jc)*A(DES['wheel_ratio'])
        ja = jc+h*de+k*dt
        require(all(x.contains(0) for x in
                    [b@(jp-jd), n@dn, e@de, *list(cr(om,e)-de), *list(cr(om,n)-dn)]),
                'differential consistency')
        columns.append([jc,jd,jp,je,jw,ja])
        omega.append(om)

    J = np.asarray(columns, object).transpose(1,2,0)
    AA = np.asarray(omega, object).T
    dec = np.full((4,4), A(0), object)
    for j,group in enumerate(row['drive'][i]['sphere']):
        a,b = (A(l).union(A(h)) for l,h in group['gains'])
        dec[2*j:2*j+2,2*j:2*j+2] = invT(A(1),a,A(1),b)
    ankle = invT(*np.asarray(data['Jp'], object).flat)
    require(len(data['rod'])==6 and len(data['foot'])>0, 'mass list')
    g = -A('9.81')
    rod_vel = [J[0]/2,J[1]/2,(J[0]+J[3])/2,(J[1]+J[2])/2,J[4],J[5]]
    work = sum(a['m']*j[2,:] for a,j in zip(data['rod'], rod_vel, strict=True))
    foot_mass = sum(a['m'] for a in data['foot'])
    first_E = sum(a['m']*(a['r']-E) for a in data['foot'])
    work += J[3,2,:]*foot_mass + AA.T@v3(first_E[1], -first_E[0], A(0))
    # Foot local derivative wrt (pitch,sig*roll). Jp owns the physical motor sign.
    work_n = sum(a['m']*(a['D'].T@data['R'][2,:]) for a in data['foot'])
    gravity = np.concatenate([dec@work,ankle@work_n])*g
    require(all(x.is_finite() for x in gravity), 'invalid gravity')
    return dict(gravity=gravity,velocity=J[3],omega=AA,dec=dec,ankle=ankle,E=E,J=J,
                plane_triple=triple,passive_det=denom)
