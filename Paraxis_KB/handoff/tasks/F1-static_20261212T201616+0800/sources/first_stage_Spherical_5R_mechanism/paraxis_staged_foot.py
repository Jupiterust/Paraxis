"""Elastic-reference virtual work and unilateral-foot statics for N0372."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation

import paraxis_contact_model as m
import paraxis_foot_requirements as f


OUT=m.OUT.parent/'N0372完整切换'
FOOT_MASS=.18
H=.05
RATED=11.16
MU=.55
MASS=15.
BW=MASS*m.G
EPS=3e-7


@dataclass(frozen=True)
class Elastic:
    stiffness: float
    rest: float
    ce: float
    oc: float
    body: float=0.
    schedule_gain: float=0.
    schedule_start: float=-.20
    schedule_width: float=.17
    schedule_source: str='CE'
    stow_gain: float=0.
    stow_start: float=-.21265
    stow_width: float=.2027
    trigger_world: bool=True
    smooth_order: int=1


def smooth_reference(t,width,order):
    if order==2:
        value=t**3*(10.+t*(-15.+6.*t))
        first=30.*t*t*(1.-t)**2/width
        return value,first
    if order==1:
        return t*t*(3.-2.*t),6.*t*(1.-t)/width
    raise ValueError('smooth_order must be 1 or 2')


def reference(st,e):
    if isinstance(e, tuple):
        outputs=[reference(st,z) for z in e]
        return (np.stack([v[0][i] for i,v in enumerate(outputs)]),
                np.stack([v[1][i] for i,v in enumerate(outputs)]))
    c=st['xyz'][:,0]-st['hip']
    oc=np.arctan2(c[:,2],c[:,0])
    oc=np.where(oc>0.,oc-2*np.pi,oc)
    oc_j=(c[:,0,None]*st['j'][:,0,2]-c[:,2,None]*st['j'][:,0,0])/np.sum(c[:,[0,2]]**2,axis=1)[:,None]
    a=st['rot'][:,:,0]
    da=np.stack([np.cross(st['angular'][:,:,i],a) for i in range(4)],axis=-1)
    ce_j=(a[:,0,None]*da[:,2]-a[:,2,None]*da[:,0])/np.sum(a[:,[0,2]]**2,axis=1)[:,None]
    v,j=(oc,oc_j) if e.schedule_source=='OC' else (st['angle'],ce_j)
    if not e.trigger_world:
        v=v-st['pitch']
    t=np.clip((v-e.schedule_start)/e.schedule_width,0.,1.)
    gate,gate_rate=smooth_reference(t,e.schedule_width,e.smooth_order)
    swivel=st['angle'] if e.trigger_world else st['angle']-st['pitch']
    r=np.clip((swivel-e.stow_start)/e.stow_width,0.,1.)
    # A smooth second cam segment for return after the first joint unloads.
    stow,rate=smooth_reference(r,e.stow_width,e.smooth_order)
    return (e.ce*st['angle']+e.oc*oc+e.body*st['pitch']+e.schedule_gain*gate+e.stow_gain*stow,
            e.ce*ce_j+e.oc*oc_j+e.schedule_gain*gate_rate[:,None]*j+e.stow_gain*rate[:,None]*ce_j)


def prepare(d,q,pitch=0.,roll=0.):
    st=f.prepare(d,q,pitch,roll)
    if st is not None:
        st.update(hip=m.positions(d,q,pitch,roll)[2],q=q)
    return st


def foot_coords(psi,com_x):
    return np.array([com_x*np.cos(psi)+.025*np.sin(psi),
                     0.,com_x*np.sin(psi)-.025*np.cos(psi)])


def free_angle(ref,e,com_x):
    neutral=ref+e.rest
    if e.stiffness<=FOOT_MASS*m.G*np.hypot(com_x,.025):
        raise ValueError('Current solver requires a strictly convex local foot potential.')
    def slope(psi):
        return e.stiffness*(psi-neutral)+FOOT_MASS*m.G*foot_coords(psi,com_x)[0]
    psi=brentq(slope,neutral-.5,neutral+.5,xtol=1e-13)
    offset=foot_coords(psi,com_x)
    return psi,e.stiffness-FOOT_MASS*m.G*offset[2]


def sole_gap(h,psi,sole):
    rear,front=sole
    return h-H*np.cos(psi)+min(-rear*np.sin(psi),front*np.sin(psi))


def angle_cap(h,sole,clear):
    if h-H<clear-EPS:
        return None
    h=max(h,H+clear)
    arm=np.array([sole[1],sole[0]])
    radius=np.hypot(H,arm)
    arc=h-clear
    bounded=np.arctan2(arm,H)-np.arccos(np.clip(arc/radius,0.,1.))
    return np.where(arc>=radius,np.pi/2,bounded)*[-1.,1.]


def airborne(st,h,elastic,sole,com_x,model,clear=0.,skip=()):
    refs,drefs=reference(st,elastic)
    alpha=[]; reactions=[]; gradients=[]; stable=[]; gaps=[]
    for leg in range(2):
        ref=refs[leg]
        e=elastic[leg] if isinstance(elastic,tuple) else elastic
        base,k_eq=free_angle(ref,e,com_x)
        eh=st['xyz'][leg,3,2]+h
        if leg in skip:
            alpha.append(0.); reactions.append(0.); gradients.append(np.zeros(4))
            stable.append(0.); gaps.append(eh-H)
            continue
        mode=model[leg] if isinstance(model,tuple) else model
        if mode=='horizontal':
            psi=0.
        elif mode=='body':
            psi=st['pitch']
        elif mode in ('limit','cam','oc_cam'):
            span=angle_cap(eh,sole,clear)
            if span is None:
                return None
            if mode=='oc_cam':
                c=st['xyz'][leg,0]-st['hip'][leg]
                ca=np.arctan2(c[2],c[0])
                allowed=ca+np.deg2rad(145.)
            else:
                allowed=span[1] if mode=='limit' else min(span[1],np.deg2rad(4))
            psi=float(np.clip(base,span[0],allowed))
        else:
            psi=base
        grip=e.stiffness*(psi-ref-e.rest)
        action=grip+FOOT_MASS*m.G*foot_coords(psi,com_x)[0]
        # Fixed-world reference has zero derivative at fixed body pose. The
        # clearance bound is itself a function of E height, so it has virtual work.
        grad=np.zeros(4)
        if mode in ('limit','cam') and abs(base-psi)>EPS and abs(psi)>EPS:
            if mode!='cam' or psi<np.deg2rad(4)-EPS:
                end=-sole[0] if psi>0 else sole[1]
                dgap=H*np.sin(psi)+end*np.cos(psi)
                grad=-st['j'][leg,3,2]/dgap
        if mode=='oc_cam' and abs(base-psi)>EPS:
            _,g=reference(st,Elastic(1.,0.,0.,1.))
            grad=g[leg]
        alpha.append(psi)
        gradients.append(grad)
        reactions.append(action)
        stable.append(k_eq)
        gaps.append(sole_gap(eh,psi,sole))
    return np.array(alpha),np.array(reactions),np.array(gradients),np.array(stable),np.array(gaps)


def statics(st,h,elastic,sole,com_x,modes,normal=None,clearance=0.,mu=.55,edge=.003,
            motor_limit=RATED,body_sole=False,air_model='cam',optimize=None,aux=None,
            prior_normal=None,normal_step=8.,matrix=False,system_mass=MASS,half_width=.05):
    """Solve one explicit contact mode. E=support, W=drive, A=caster, F=airborne."""
    if st is None:
        return None
    refs,drefs=reference(st,elastic)
    xyz=st['xyz']
    psi=np.zeros(2); dpsi=np.zeros((2,4)); reaction=np.zeros(2)
    heights=np.zeros(2); restoring=np.zeros(2)
    blocks=[]
    wheel_z=st['w'][:,2]+h; caster_z=st['a'][:,2]+h
    for leg,mode in enumerate(modes):
        e=xyz[leg,3]
        planted='E' in mode
        if planted:
            if abs(st['rot'][leg,2,1])>2e-5:
                return None
            psi[leg]=st['pitch'] if body_sole else 0.
        else:
            case=airborne(st,h,elastic,sole,com_x,air_model,clearance,
                          skip=tuple(i for i,s in enumerate(modes) if 'E' in s))
            if case is None:
                return None
            angles,load,jac,stability,_=case
            psi[leg]=angles[leg]; dpsi[leg]=jac[leg]
            reaction[leg]=load[leg]; restoring[leg]=stability[leg]
        heights[leg]=sole_gap(e[2]+h,psi[leg],sole)
        if heights[leg]<-EPS or min(wheel_z[leg],caster_z[leg])<-EPS:
            return None
        if planted and abs(heights[leg])>EPS:
            return None
        if not planted and heights[leg]+EPS<clearance:
            return None
        if planted:
            rot=Rotation.from_euler('y',-psi[leg]).as_matrix()
            inset=0. if body_sole and abs(psi[leg])>EPS else edge
            for a,b in product((-sole[0]+inset,sole[1]-inset),(-half_width+edge,half_width-edge)):
                r=rot@np.array([a,b,-H])
                if abs(e[2]+r[2]+h)>EPS:
                    continue
                angular=st['angular'][leg].copy()
                angular[1]=-dpsi[leg]  # pitch supplied by spring/reference, not the CPE frame
                jac=st['j'][leg,3]+np.cross(angular.T,r).T
                blocks.append((leg,0,e+r,jac,e))
        for typ,flag,patch,jac,gap in ((1,'W',st['w'][leg],st['patch'][leg],wheel_z[leg]),
                                       (2,'A',st['a'][leg],st['j'][leg,5],caster_z[leg])):
            if flag in mode:
                if abs(gap)>EPS:
                    return None
                blocks.append((leg,typ,patch,jac,xyz[leg,3+typ]))
    if not blocks:
        return None
    offsets=np.array([foot_coords(theta,com_x) for theta in psi])
    excess=system_mass-MASS
    body_center=Rotation.from_euler('xy',[st['roll'],-st['pitch']]).apply([0.,0.,.075])
    com=(MASS*st['com']+excess*body_center+FOOT_MASS*offsets.sum(axis=0))/system_mass
    laws=elastic if isinstance(elastic,tuple) else (elastic,elastic)
    spring=np.array([law.stiffness*(psi[i]-refs[i]-law.rest) for i,law in enumerate(laws)])
    gravity=st['gravity'].copy()
    spring_motor=np.zeros(8)
    pure_elastic=np.zeros(8)
    stop_motor=np.zeros(8)
    for leg in range(2):
        # Q_elastic = k*delta * (d_ref - d_psi). Stow is a reaction
        # at an internal constraint, with both its ends in virtual work.
        spring_leg=spring[leg]*(drefs[leg]-dpsi[leg])
        gravity_foot=-FOOT_MASS*m.G*offsets[leg,0]*dpsi[leg]
        spring_motor[4*leg:4*leg+4]=st['decode'][leg]@spring_leg
        pure_elastic[4*leg:4*leg+4]=st['decode'][leg]@(spring[leg]*drefs[leg])
        stop_motor[4*leg:4*leg+4]=st['decode'][leg]@(-(spring[leg]+FOOT_MASS*m.G*offsets[leg,0])*dpsi[leg])
        gravity[4*leg:4*leg+4]+=st['decode'][leg]@(spring_leg+gravity_foot)
    count=3*len(blocks)+1
    eq=np.zeros((6,count)); ae=np.zeros((2,count)); motors=np.zeros((8,count))
    norm=np.zeros((2,3,count)); bounds=[]; rules=[]; rhs=[]
    for i,(leg,typ,point,jac,pivot) in enumerate(blocks):
        ix=slice(3*i,3*i+3)
        eq[:3,ix]=np.eye(3)
        eq[3:,ix]=np.cross(point-com,np.eye(3)).T
        motors[4*leg:4*leg+4,ix]=st['decode'][leg]@jac.T
        norm[leg,typ,3*i+2]=1
        bounds.extend(([(0.,0.)]*2 if typ==2 else [(None,None)]*2)+[(0.,None)])
        for t in np.arange(8)*np.pi/4:
            row=np.zeros(count); row[ix]=[np.cos(t),np.sin(t),-mu*np.cos(np.pi/8)]
            rules.append(row); rhs.append(0.)
        lever=np.cross(point-pivot,np.eye(3)).T
        if typ==0:
            ae[leg,ix]=lever[1]
        if typ==1:
            row=np.zeros(count); row[ix]=st['n'][leg]@lever
            rules.extend([row,-row]); rhs.extend([4.,4.])
    b=[0.,0.,system_mass*m.G,0.,0.,0.]
    for leg,mode in enumerate(modes):
        if 'E' in mode and not body_sole:
            eq=np.vstack((eq,ae[leg]))
            b.append(-spring[leg]-FOOT_MASS*m.G*offsets[leg,0])
    if normal:
        for (leg,typ),value in normal.items():
            eq=np.vstack((eq,norm[leg,typ])); b.append(value)
    if aux:
        for (leg,typ),value in aux.items():
            rules.append(-norm[leg,typ]); rhs.append(-value)
    if prior_normal is not None:
        for row,value in zip(norm.reshape(6,count),prior_normal.ravel()):
            rules.extend([row,-row]); rhs.extend([value+normal_step,normal_step-value])
    objective=np.zeros(count); objective[-1]=1
    for side in (-1,1):
        for row,g in zip(motors,gravity):
            rules.append(side*row-objective); rhs.append(-side*g)
    if optimize:
        leg,typ,sign=optimize
        objective=-sign*norm[leg,typ]
    bounds.append((0.,motor_limit))
    if matrix:
        G=np.zeros((2,3,3,count))
        P=np.zeros((2,2,count))
        for i,(leg,typ,pt,_,pivot) in enumerate(blocks):
            G[leg,typ,:,3*i:3*i+3]=np.eye(3)
            if typ==0:
                P[leg,:,3*i+2]=(pt-pivot)[:2]
        return dict(eq=eq,b=np.array(b),ub=np.array(rules),u=np.array(rhs),bounds=bounds,force=G,cop=P,
                    active=modes,m_motor=motors,g_motor=gravity,reference_motor=pure_elastic,stop_motor=stop_motor,
                    gravity_motor=st['gravity'],spring_foot=-spring,stop_foot=reaction,
                    foot_gap=heights,wheel_gap=wheel_z,caster_gap=caster_z,angles=psi,com=com,
                    contact_blocks=tuple((leg,typ,pt[:2]) for leg,typ,pt,_,_ in blocks))
    solution=linprog(objective,A_ub=rules,b_ub=rhs,A_eq=eq,b_eq=b,bounds=bounds,method='highs')
    if not solution.success:
        return None
    contacts=solution.x[:-1].reshape(-1,3)
    F=np.zeros((2,3,3)); M=np.zeros((2,3))
    xy=np.zeros((2,2)); contacts_xy=[]
    for (leg,typ,p,_,_),load in zip(blocks,contacts):
        F[leg,typ]+=load
        if load[2]>1e-6:
            contacts_xy.append(p[:2])
        if typ==0:
            delta=p-xyz[leg,3]
            xy[leg]+=delta[:2]*load[2]
            M[leg]-=np.cross(delta,load)
    nz=F[:,0,2,None]
    cop=np.divide(xy,nz,out=np.full_like(xy,np.nan),where=nz>1e-7)
    finite=np.isfinite(cop[:,0])
    cm=np.minimum(np.minimum(cop[:,0]+sole[0],sole[1]-cop[:,0]),half_width-abs(cop[:,1]))
    horizontal=np.linalg.norm(F[...,:2],axis=2)
    ratio=np.divide(horizontal,mu*F[...,2],out=np.zeros_like(horizontal),where=F[...,2]>1e-6)
    p=np.array([point[:2] for leg,t,point,_,_ in blocks if F[leg,t,2]>1e-6])
    margin=m.geometric_margin(p,com[:2])
    return dict(psi=psi,reactions=reaction,stability=restoring,forces=F,foot_moment=M,
                spring_moment=-spring,spring_motor= -spring_motor,
                motors=-(motors@solution.x+gravity),cop=cop,margin=margin,
                foot_gap=heights,wheel_gap=wheel_z,caster_gap=caster_z,com=com,
                friction=float(ratio.max()),cop_margin=float(cm[finite].min()) if finite.any() else None)
