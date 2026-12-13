"""Three-dimensional Paraxis contact and quasi-static load model, units m/N/rad."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation

import optimize_footwheel_b2 as r2
import search_footwheel as planar
from screen_four_angles import kinematics


OUT = r2.OUT.parent / "第三轮"
G = 9.81
RATED = 11.16
LIMIT = 30.47
TRACK = .40
PHASE = np.deg2rad(planar.BASE_ANGLES)
MU = .55
GAP_TOL = 2e-6


@dataclass
class Design:
    name: str
    row: np.ndarray
    central: bool = False
    wheel_mass: float = 1.0
    aux_added_mass: float = 0.
    ankle_limit: float = 0.
    foot_half: float = .09
    phi_limit: float = 40.
    theta_limit: float = 5.

    def __post_init__(self):
        ce,pd,_,_,p_side=planar.constants(self.row[:10])
        self.lengths=np.array([self.row[0],self.row[1],ce,pd])/1000
        self.branch=p_side
        self.radius=self.row[5]/1000
        self.aux_radius=self.row[11]/1000
        self.wheel_ratio=self.row[6]
        self.caster_offset=self.row[[10,12]]/1000


def vectors(a):
    phi,theta=np.moveaxis(a,-1,0)
    return np.stack((np.sin(theta)*np.sin(phi),np.cos(theta),
                     -np.sin(theta)*np.cos(phi)),axis=-1)


def spherical(q,design):
    phi,theta=np.moveaxis(q,-1,0)
    delta=[]; mappings=[]
    for group,(alpha,beta) in enumerate(((60,50),(65,45))):
        _,angle,gain=kinematics([alpha]*2,[beta]*2,np.rad2deg(theta[...,group])[None,:],0.)
        _,zero,_=kinematics([alpha]*2,[beta]*2,np.array([90.]),0.)
        off=angle.T
        h=gain.T
        dq=phi[...,group,None]-PHASE[group]+np.deg2rad(off-zero[:,0])
        delta.append(dq)
        mappings.append(np.stack((np.ones_like(h),h),axis=-1))
    return np.stack(delta,axis=-2),np.stack(mappings,axis=-3)


def leg_geometry(d,q):
    w=vectors(q)
    c0,d0,ce,pd=d.lengths
    c=w[...,0,:]*c0; b=w[...,1,:]*d0
    normal=np.cross(w[...,0,:],w[...,1,:])
    norm=np.linalg.norm(normal,axis=-1)
    normal/=np.maximum(norm[...,None],1e-9)
    # Keep the same normal orientation and circle root as the planar B leg.
    normal=np.where(normal[...,1,None]>0,-normal,normal)
    line=b-c
    span=np.linalg.norm(line,axis=-1)
    u=line/np.maximum(span[...,None],1e-9)
    cp=ce*d.row[4]
    along=(cp**2-pd**2+span**2)/(2*np.maximum(span,1e-9))
    h2=cp**2-along**2
    p=c+along[...,None]*u+d.branch*np.sqrt(np.maximum(h2,0))[...,None]*np.cross(normal,u)
    e=c+(p-c)/d.row[4]
    forward=(e-c)/ce
    caster=c+d.caster_offset[0]*forward+d.caster_offset[1]*np.cross(normal,forward)
    wheel=c+d.wheel_ratio*(e-c)
    points=np.stack((c,b,p,e,wheel,caster),axis=-2)
    return points,normal,(norm>1e-6)&(h2>1e-9)


def orientations(phi,plane_roll=0.):
    """Rotate each closed lower linkage's starting plane about its forward axis."""
    phi=np.asarray(phi)
    bend=np.broadcast_to(np.asarray(plane_roll),phi.shape[:-1])[...,None]
    x=np.sin(phi); z=-np.cos(phi)
    return np.stack((np.arctan2(x,-z*np.cos(bend)),np.arccos(-z*np.sin(bend))),axis=-1)


def transform(points,normal,pitch,roll):
    rot=Rotation.from_euler('xy',[roll,-pitch]).as_matrix()
    origins=np.array([[0.,-TRACK/2,0.],[0.,TRACK/2,0.]])
    return (points+origins[:,None])@rot.T,normal@rot.T,origins@rot.T


def wheel_contact(centres,normals,radius):
    vertical=np.array([0.,0.,1.])
    projection=vertical-normals*normals[...,2,None]
    return centres-radius*projection/np.linalg.norm(projection,axis=-1,keepdims=True)


def link_mass_points(d,pts,hips):
    c,b,p,e,w,a=np.moveaxis(pts,-2,0)
    # Approximate rod linear mass densities and foot mass, fixed across total mass scenarios.
    segment_mass=np.array([.52*d.lengths[0],.52*d.lengths[1],.40*d.lengths[2],.48*d.lengths[3],.18])
    links=np.stack(((hips+c)/2,(hips+b)/2,(c+e)/2,(b+p)/2,e),axis=-2)
    weights=np.tile(np.r_[segment_mass,d.wheel_mass,.23+d.aux_added_mass],(2,1))
    masses=np.concatenate((links,w[:,None],a[:,None]),axis=1)
    if d.central:
        weights[1,-1]=0.
        masses[0,-1,1]=0.
    return masses,weights


def positions(d,q,pitch,roll):
    local,n,regular=leg_geometry(d,q)
    xyz,normal,hips=transform(local,n,pitch,roll)
    wheel=wheel_contact(xyz[:,4],normal,d.radius)
    caster=xyz[:,5]-[0.,0.,d.aux_radius]
    if d.central:
        caster[0,1]=0.
        caster[1,2]=np.inf
    return xyz,normal,hips,wheel,caster,regular


def gaps_for(d,q,pitch,roll):
    xyz,n,hip,w,a,regular=positions(d,q,pitch,roll)
    geo=np.column_stack((xyz[:,3,2]-.050,w[:,2],a[:,2]))
    height=-geo.min()
    return height,geo+height,regular


def mass_state(d,xyz,hip,pitch,roll,system_mass):
    mass,weight=link_mass_points(d,xyz,hip)
    chassis_mass=system_mass-6.24-weight.sum()
    if chassis_mass<0:
        raise ValueError("Mass budget below fixed mass assumptions")
    rot=Rotation.from_euler('xy',[roll,-pitch]).as_matrix()
    central_mass=chassis_mass*(np.array([0.,0.,.075])@rot.T)
    com=((mass*weight[...,None]).sum((0,1))+central_mass)/system_mass
    return com,weight,chassis_mass


def kinematic_clearance(d,q):
    # Same projected envelope checks as round two, in the actual plane of each leg.
    pts,n,ok=leg_geometry(d,q)
    c,dd,p,e,w,a=np.moveaxis(pts,-2,0)
    distance=np.linalg.norm
    def seg(pt,a,b):
        v=b-a
        s=np.clip(np.sum((pt-a)*v,axis=-1)/np.maximum(np.sum(v*v,axis=-1),1e-10),0,1)
        return distance(pt-a-v*s[...,None],axis=-1)
    z=np.zeros_like(c)
    ca=c*.084562/d.lengths[0]; da=dd*.084562/d.lengths[1]
    gap=np.minimum.reduce((seg(z,c,e)-.060,seg(z,dd,p)-.060,seg(w,dd,p)-d.radius-.007,
                          seg(w,ca,c)-d.radius-.007,seg(w,da,dd)-d.radius-.007,
                          distance(w,axis=-1)-d.radius-.053,
                          distance(w-e,axis=-1)-d.radius-.05,
                          distance(a-w,axis=-1)-d.radius-d.aux_radius,
                          seg(a,dd,p)-d.aux_radius-.007, distance(a,axis=-1)-d.aux_radius-.053,
                          seg(a,da,dd)-d.aux_radius-.007,
                          distance(a-e,axis=-1)-d.aux_radius-.05,
                          seg(e,dd,p)-.057))
    return float(gap.min()) if ok.all() else -1.


def jacobians(d,q,pitch,roll):
    step=2e-6
    J=np.zeros((2,6,3,4))
    N=np.zeros((2,3,4))
    for index in range(4):
        a=q.copy(); b=q.copy()
        a[:,index//2,index%2]+=step
        b[:,index//2,index%2]-=step
        p,m,*_=positions(d,a,pitch,roll)
        n,o,*_=positions(d,b,pitch,roll)
        J[...,index]=(p-n)/(2*step)
        N[...,index]=(m-o)/(2*step)
    return J,N


def geometric_margin(xy,com):
    a=np.unique(np.asarray(xy),axis=0)
    if len(a)<3 or np.linalg.matrix_rank(a-a[0],tol=1e-8)<2:
        a=a[0] if len(a)==1 else a
        if a.ndim==1:
            return -float(np.linalg.norm(com-a))
        v=a[-1]-a[0]; t=np.clip((com-a[0])@v/max(v@v,1e-12),0,1)
        return -float(np.linalg.norm(com-a[0]-t*v))
    eq=ConvexHull(a).equations
    return float(np.min(-(eq[:,:2]@com+eq[:,2])))


def contact_model(d,q,pitch,roll,system_mass,eff=.80,mu=MU,deploy=(0.,0.)):
    xyz,n,hip,w,a,regular=positions(d,q,pitch,roll)
    height,gaps,_=gaps_for(d,q,pitch,roll)
    j,dn=jacobians(d,q,pitch,roll)
    dq,inv=spherical(q,d)
    if not (regular.all() and np.isfinite(inv).all()):
        return None
    com,weight,chassis_mass=mass_state(d,xyz,hip,pitch,roll,system_mass)
    gravity=np.zeros(8); decoder=[]
    for leg in range(2):
        m0,m1,m2,m3,m4,mw,ma=weight[leg]
        jleg=j[leg]
        value=(m0*jleg[0]/2+m1*jleg[1]/2+m2*(jleg[0]+jleg[3])/2
               +m3*(jleg[1]+jleg[2])/2+m4*jleg[3]+mw*jleg[4]+ma*jleg[5])
        # tau_motor = Aq^{-T} Q for each fully coupled spherical subgroup.
        decode=np.zeros((4,4))
        decode[:2,:2]=np.linalg.inv(inv[leg,0].T)
        decode[2:,2:]=np.linalg.inv(inv[leg,1].T)
        gravity[4*leg:4*leg+4]=decode@(-G*value[2])
        decoder.append(decode)
    blocks=[]
    for leg,kind in product(range(2),('E','W','A')):
        index='EWA'.index(kind)
        gap=gaps[leg,index]-(deploy[leg] if kind=='A' else 0.)
        if abs(gap)>GAP_TOL:
            continue
        if kind=='E':
            center=xyz[leg,3]-[0,0,.05]
            corners=[center+[dx,dy,0] for dx,dy in product((-d.foot_half,d.foot_half),(-.05,.05))]
            blocks.extend((leg,kind,p,j[leg,3],xyz[leg,3]) for p in corners)
        elif kind=='W':
            # The wheel force acts at the tyre patch. J includes displacement
            # induced by changing camber, while rolling spin is handled below.
            projection=np.array([0.,0.,1.])-n[leg]*n[leg,2]
            length=np.linalg.norm(projection)
            dp=-dn[leg]*n[leg,2]-np.outer(n[leg],dn[leg,2])
            jp=j[leg,4]-d.radius*(dp/length-np.outer(projection,projection@dp)/length**3)
            blocks.append((leg,kind,w[leg],jp,xyz[leg,4]))
        else:
            blocks.append((leg,kind,a[leg]-[0,0,deploy[leg]],j[leg,5],xyz[leg,5]))
    if not blocks:
        return None
    nb=len(blocks)
    size=nb*3+1
    eq=np.zeros((6,size)); tg=np.zeros((8,size))
    inequalities=[]; limits=[]; bounds=[]
    ankles=np.zeros((2,3,size)); wheels=[]
    for i,(leg,kind,p,jp,pivot) in enumerate(blocks):
        cols=slice(3*i,3*i+3)
        eq[:3,cols]=np.eye(3)
        eq[3:,cols]=np.cross(p-com,np.eye(3)).T
        tg[4*leg:4*leg+4,cols]=decoder[leg]@jp.T
        bounds.extend([(0.,0.) if kind=='A' else (None,None)]*2+[(0.,None)])
        for angle in np.arange(8)*np.pi/4:
            line=np.zeros(size); line[cols]=[np.cos(angle),np.sin(angle),-mu*np.cos(np.pi/8)]
            inequalities.append(line); limits.append(0.)
        cp=np.cross(p-pivot,np.eye(3)).T
        if kind=='E':
            ankles[leg,:,cols]=cp
        if kind=='W':
            wheel_row=np.zeros(size); wheel_row[cols]=n[leg]@cp
            wheels.append(wheel_row)
    ub=np.zeros(size); ub[-1]=1.
    for plus in (1,-1):
        for line,offset in zip(tg,gravity):
            inequalities.append(plus*line-ub); limits.append(-plus*offset)
        for wheel in wheels:
            inequalities.append(plus*wheel); limits.append(4.)
    eq_rhs=[0.,0.,system_mass*G,0.,0.,0.]
    for axis_rows in ankles:
        if not np.any(axis_rows):
            continue
        if d.ankle_limit==0.:
            eq=np.vstack((eq,axis_rows))
            eq_rhs.extend([0.]*3)
        else:
            for axis in axis_rows:
                inequalities.extend([axis,-axis]); limits.extend([d.ankle_limit]*2)
    bounds.append((0.,None))
    result=linprog(ub,A_ub=np.asarray(inequalities),b_ub=limits,A_eq=eq,b_eq=eq_rhs,
                   bounds=bounds,method='highs')
    pos=[p[:2] for _,_,p,_,_ in blocks]
    physical=[(p if kind!='E' or d.ankle_limit else pivot)[:2] for _,kind,p,_,pivot in blocks]
    moment_from_contacts=np.full((2,3,3),np.nan)
    mu_margin=np.full((2,3),np.nan)
    if result.success:
        torque=-(tg@result.x+gravity)
        for i,(leg,kind,*_) in enumerate(blocks):
            index='EWA'.index(kind)
            if not np.isfinite(moment_from_contacts[leg,index,0]):
                moment_from_contacts[leg,index]=0.
            moment_from_contacts[leg,index]+=result.x[3*i:3*i+3]
        mu_margin=mu*moment_from_contacts[...,2]-np.linalg.norm(moment_from_contacts[...,:2],axis=-1)
    else:
        torque=np.full(8,np.nan)
    return dict(height=height,gaps=gaps,xyz=xyz,normal=n,hips=hip,com=com,dq=np.rad2deg(dq).flatten(),
                fixed_mass=system_mass-chassis_mass,chassis_mass=chassis_mass,force=moment_from_contacts,
                friction_margin=mu_margin,torque=torque,success=bool(result.success),
                margin=geometric_margin(physical,com[:2]),foot_polygon=geometric_margin(pos,com[:2]),
                angle_ok=bool(np.max(abs(np.rad2deg(dq)))<=d.phi_limit+1e-5 and
                              np.max(abs(np.rad2deg(q[...,1])-90))<=d.theta_limit+1e-5),
                roll=roll,pitch=pitch,torque_limit_multiplier=eff/.80,
                clearance=kinematic_clearance(d,q))
