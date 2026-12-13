"""Inverse sole sizing and fixed-foot contact search for round four of Paraxis."""

import csv
import json

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, csr_matrix, hstack, vstack
from scipy.spatial.transform import Rotation
from scipy.stats import qmc

import paraxis_contact_model as m
import paraxis_contact_paths as paths
import search_footwheel as k
from support_footwheel_b2 import first_contact_states


OUT=m.OUT.parent/'脚掌需求反求'
MASS=15.
TOL=2e-7
TARGET=.20*MASS*m.G
HALVES=(.035,.045,.055,.065,.075,.090,.105,.120,.135)
OFFSETS=(-.055,-.04,-.025,-.0125,0.,.0125,.025,.04,.055)
CAPS=(0.,2.,5.,10.,15.,20.)


def designs():
    pool=json.loads((m.OUT/'第三轮_轮径局部复筛.json').read_text('utf-8'))['top']
    selected=next(x for x in pool if x['source']=='N0524' and x['radius_case']=='200')
    return {'N0372':paths.read_designs()['N0372'],
            'N0524-200':m.Design('N0524-200',np.array(selected['row']),phi_limit=40.)}


def frames(d,q,pitch,roll):
    points,normals,hips,w,a,reg=m.positions(d,q,pitch,roll)
    forward=(points[:,3]-points[:,0])/d.lengths[2]
    y=-normals
    up=np.cross(forward,y)
    basis=np.stack((forward,y,up),axis=-1)
    return points,normals,hips,w,a,reg,basis


def prepare(d,q,pitch=0.,roll=0.,lock=None):
    xyz,n,hip,w,a,reg,rot=frames(d,q,pitch,roll)
    if not reg.all():
        return None
    com,weights,_=m.mass_state(d,xyz,hip,pitch,roll,MASS)
    j,dn=m.jacobians(d,q,pitch,roll)
    dq,inv=m.spherical(q,d)
    if not np.isfinite(dq).all():
        return None
    cpe_angle=np.arctan2(rot[:,2,0],rot[:,0,0])
    # Virtual rotations of the CPE frame relative to the sole and ground.
    wj=np.empty((2,3,4))
    for z in range(4):
        du=(j[:,3,:,z]-j[:,0,:,z])/d.lengths[2]
        dy=-dn[:,:,z]
        dz=np.cross(du,rot[:,:,1])+np.cross(rot[:,:,0],dy)
        wj[:,:,z]=.5*(np.cross(rot[:,:,0],du)+np.cross(rot[:,:,1],dy)+np.cross(rot[:,:,2],dz))
    gv=[]; decode=[]; patch=[]
    for i,(ma,ji) in enumerate(zip(weights,j)):
        a0,a1,a2,a3,foot,wheel,aux=ma
        grav=(a0*ji[0]/2+a1*ji[1]/2+a2*(ji[0]+ji[3])/2
              +a3*(ji[1]+ji[2])/2+foot*ji[3]+wheel*ji[4]+aux*ji[5])
        inverse=np.zeros((4,4))
        inverse[:2,:2]=np.linalg.inv(inv[i,0].T)
        inverse[2:,2:]=np.linalg.inv(inv[i,1].T)
        decode.append(inverse)
        gv.extend(inverse@(-m.G*grav[2]))
        pp=np.array([0.,0.,1.])-n[i]*n[i,2]
        sp=np.linalg.norm(pp)
        dp=-dn[i]*n[i,2]-np.outer(n[i],dn[i,2])
        patch.append(ji[4]-d.radius*(dp/sp-np.outer(pp,pp@dp)/sp**3))
    return dict(design=d,xyz=xyz,n=n,w=w,a=a,com=com,j=j,angular=wj,patch=patch,
                gravity=np.array(gv),decode=decode,phi=dq,rot=rot,pitch=pitch,roll=roll,
                angle=cpe_angle, lock=lock,
                gap=np.column_stack((xyz[:,3,2]-.05,w[:,2],a[:,2])))


def contact_lp(st,model,half,offset,cap=0.,wheel_force=None,minimum_joint=False,
               reserve=0.,eta=.80,spring=None,matrix=False,half_width=.05,
               slider=None, minimum_wheel=None, foot_reference=None, wheel_bias=None, contact_mu=None,
               wheel_only_opt=False):
    xyz,n,w,a,com,j,decode=(st[key] for key in ('xyz','n','w','a','com','j','decode'))
    mu=m.MU if contact_mu is None else contact_mu
    ang=st['angle']
    gaps=st['gap']
    if foot_reference is not None:
        r=Rotation.from_euler('y',-foot_reference).as_matrix()
        shift=np.array([[x+offset,y,-.05] for x in (-half,half) for y in (-half_width,half_width)])
        floor=xyz[:,3,2]+(shift@r.T)[:,2].min()
        height=-min(floor.min(),gaps[:,1:].min())
    else:
        height=-gaps.min()
    blocks=[]
    sole=np.full((2,4,3),np.nan)
    # Locked degrees are relative to the actual CPE rotation at engagement.
    for leg in range(2):
        pivot=xyz[leg,3]
        cpe=st['rot'][leg]
        angle=st['lock'][leg] if st['lock'] is not None else None
        pitch_locked=model=='F3' and angle is not None
        rot=(Rotation.from_euler('y',-foot_reference).as_matrix() if foot_reference is not None
             else cpe@Rotation.from_euler('y',angle).as_matrix() if pitch_locked else np.eye(3))
        if model in ('F1','F2','F3') and not pitch_locked:
            # Free pitch can level a foot only when the hinge axis lies in the ground plane.
            if abs(cpe[2,1])>2e-6 and abs(gaps[leg,0]+height)<TOL:
                return None
        inset=0. if foot_reference is not None and abs(foot_reference)>TOL else reserve
        shift=np.array([[x+offset,y,-.05] for x in (-half+inset,half-inset)
                        for y in (-half_width+inset,half_width-inset)])
        sole[leg]=pivot+shift@rot.T
        if np.min(sole[leg,:,2]+height)<-TOL:
            return None
        for pos in sole[leg]:
            if abs(pos[2]+height)<TOL:
                # Force plus the moment transferred at E both load the leg.
                lever=pos-pivot
                jfoot=j[leg,3] if foot_reference is not None else j[leg,3]+np.cross(st['angular'][leg].T,lever).T
                blocks.append((leg,0,pos,jfoot))
        for kind,pos,jpoint in ((1,w[leg],st['patch'][leg]),(2,a[leg],j[leg,5])):
            level=st.get('terrain',(0.,0.))[leg] if kind==1 else 0.
            if abs(pos[2]+height-level)<TOL:
                blocks.append((leg,kind,pos,jpoint))
    if not blocks:
        return None
    length=3*len(blocks)+1
    eq=np.zeros((6,length)); motor=np.zeros((8,length)); ank=np.zeros((2,3,length))
    loads=np.zeros((2,3,length)); normal_torque=[]; bounds=[]; planes=[]; rhs=[]
    axial=np.zeros((2,length))
    for i,(leg,typ,point,jac) in enumerate(blocks):
        col=slice(3*i,3*i+3)
        eq[:3,col]=np.eye(3)
        eq[3:,col]=np.cross(point-com,np.eye(3)).T
        motor[4*leg:4*leg+4,col]=decode[leg]@jac.T
        loads[leg,typ,3*i+2]=1.
        bounds.extend([(0.,0.) if typ==2 else (None,None)]*2+[(0.,None)])
        for t in np.arange(8)*np.pi/4:
            v=np.zeros(length); v[col]=[np.cos(t),np.sin(t),-mu*np.cos(np.pi/8)]
            planes.append(v); rhs.append(0.)
        if typ==0:
            ank[leg,:,col]=np.cross(point-xyz[leg,3],np.eye(3)).T
        if typ==1:
            row=np.zeros(length)
            row[col]=n[leg]@np.cross(point-xyz[leg,4],np.eye(3)).T
            normal_torque.append(row)
            if slider is not None:
                axial[leg,col]=slider[leg][0]
    opt=np.zeros(length); opt[-1]=1
    total=[0.,0.,MASS*m.G,0.,0.,0.]
    if wheel_force is not None:
        for leg,value in enumerate(wheel_force):
            eq=np.vstack((eq,loads[leg,1]))
            total.append(value)
    if minimum_wheel is not None:
        for leg,value in enumerate(minimum_wheel):
            if value:
                planes.append(-loads[leg,1]); rhs.append(-value)
    if slider is not None:
        for row,(_,mode,target) in zip(axial,slider):
            if mode=='open':
                continue
            if mode=='spring':
                eq=np.vstack((eq,row)); total.append(target)
            elif mode=='top':
                planes.append(row); rhs.append(target)
            else:
                planes.append(-row); rhs.append(-target)
    for leg in range(2):
        if not np.any(ank[leg]):
            continue
        if model=='F0':
            eq=np.vstack((eq,ank[leg])); total.extend([0.]*3)
        elif model=='F1' or (model=='F3' and st['lock'][leg] is None):
            eq=np.vstack((eq,ank[leg,1])); total.append(0.)
        elif model=='F2':
            if spring is not None:
                predicted=spring[0]*ang[leg]+spring[1]
                eq=np.vstack((eq,ank[leg,1])); total.append(predicted)
            for s in (-1,1):
                row=s*ank[leg,1]
                planes.append(row-opt if not minimum_joint else row)
                rhs.append(0. if not minimum_joint else cap)
    for s in (-1,1):
        planes.extend(s*row for row in normal_torque)
        rhs.extend([4.]*len(normal_torque))
        for row,grav in zip(motor,st['gravity']):
            planes.append(s*row-opt if minimum_joint else s*row)
            rhs.append(-s*grav if minimum_joint else cap*0.+m.RATED*eta/.80-s*grav)
    bounds.append((0.,cap) if model=='F2' and not minimum_joint else (0.,None))
    if matrix:
        return np.asarray(planes),np.asarray(rhs),eq,np.asarray(total),bounds,ank[:,1]
    if wheel_bias is not None:
        if wheel_only_opt:
            opt.fill(0.)
        opt-=np.asarray(wheel_bias)@loads[:,1,:]
    solution=linprog(opt,A_ub=planes,b_ub=rhs,A_eq=eq,b_eq=total,bounds=bounds,method='highs')
    if not solution.success:
        return None
    f=solution.x[:-1].reshape(-1,3)
    tot=np.zeros((2,3,3)); cop=np.zeros((2,2)); ankle=np.zeros((2,3))
    for (leg,typ,point,_),force in zip(blocks,f):
        tot[leg,typ]+=force
        if typ==0:
            cop[leg]+=(point-xyz[leg,3])[:2]*force[2]
            ankle[leg]-=np.cross(point-xyz[leg,3],force)
    cop=np.divide(cop,tot[:,0,2,None],out=np.full_like(cop,np.nan),where=tot[:,0,2,None]>1e-7)
    return dict(ankle=ankle,force=tot,cop=cop,angle=ang,load_max=float(abs(ankle[:,1]).max()),
                motors=-(motor@solution.x+st['gravity']),height=height,gaps=gaps+height,
                xyz=xyz,com=com,friction=m.MU*tot[...,2]-np.linalg.norm(tot[...,:2],axis=-1))


def batch_poses(d,hs,xs,pitch,spread):
    x=np.stack((xs+spread/2,xs-spread/2),axis=-1)
    z=np.broadcast_to((.05-hs)[...,None],x.shape)
    target=k.rotate(np.stack((x,z),axis=-1),np.rad2deg(-pitch)[...,None])
    shape=x.shape
    coords,ok=k.inverse(np.broadcast_to(d.row[:10],(x.size,10)),target.reshape(-1,2)*1000)
    coords=tuple(v.reshape(*shape,2) for v in coords)
    ok=ok.reshape(shape)
    gamma=np.stack([k.azimuth(v) for v in coords[:2]],axis=-1)
    q=m.orientations(np.deg2rad(gamma))
    pts,_,reg=m.leg_geometry(d,q)
    z_world=pts[...,0]*np.sin(pitch)[...,None,None]+pts[...,2]*np.cos(pitch)[...,None,None]
    gaps=z_world[...,[4,5]]+hs[...,None,None]-[d.radius,d.aux_radius]
    weight,link,foot,wx,ax=(.52*d.lengths[0],.52*d.lengths[1],.18,d.wheel_mass,.23)
    c,b,p,e,w,a=np.moveaxis(pts,-2,0)
    mp=weight*c/2+link*b/2+.4*d.lengths[2]*(c+e)/2+.48*d.lengths[3]*(b+p)/2+foot*e+wx*w+ax*a
    mass_left=MASS-6.24-2*(weight+link+.4*d.lengths[2]+.48*d.lengths[3]+foot+wx+ax)
    comx=((mp[...,0]*np.cos(pitch)[...,None]-mp[...,2]*np.sin(pitch)[...,None]).sum(axis=-1)
          -mass_left*.075*np.sin(pitch))/MASS
    return q,gaps,ok.all(axis=-1)&reg.all(axis=-1),gamma,comx


def generate(d):
    parts=list(first_contact_states(d.row,'W',np.arange(385.,701.,4.),np.arange(-24.,25.,2.),d.phi_limit))
    if not parts:
        return []
    ep=np.concatenate(parts)
    rng=np.random.default_rng(561)
    # Screen 65,536 independently sampled endpoints and six profile parameters.
    n=65536
    pick=rng.integers(len(ep),size=n)
    r=qmc.Sobol(6,scramble=True,seed=35).random_base2(16)
    spread=-.46+.92*r[:,0]
    hs=ep[pick,0]/1000
    pe=np.deg2rad(ep[pick,1])
    xs=ep[pick,2]/1000-spread/2
    profile=r[:,1:]*2-1
    initial=paths.standing(d,MASS)[1]/1000+.060*profile[:,0]
    t=np.linspace(0,1,41)
    curve=t*(1-t)*4
    h=.8+(hs[:,None]-.8)*t
    x=initial[:,None]+(xs[:,None]-initial[:,None])*t+curve*.13*profile[:,1,None]
    x+=curve*(2*t-1)*.09*profile[:,2,None]
    pitch=pe[:,None]*t+curve*.23*profile[:,3,None]+curve*(2*t-1)*.17*profile[:,4,None]
    viable=[]
    for i in range(0,n,1200):
        ii=slice(i,i+1200)
        q,gap,ok,g,com=batch_poses(d,h[ii],x[ii],pitch[ii],spread[ii,None])
        pass0=(ok.all(axis=1)&(gap.min(axis=(1,2,3))>=-1e-7)
               &(abs(g-k.BASE_ANGLES).max(axis=(1,2,3))<=d.phi_limit)
               &(np.abs(gap[:,-1,0,0])<1e-7))
        for j in np.flatnonzero(pass0):
            z=i+j
            offset=com[j]-x[z]
            demand=float(np.max(abs(offset))*MASS*m.G/2)
            span=float(np.ptp(offset))
            # Prefer moderate foot spacing, low CoP travel, and low peak required moments.
            score=demand+.012*abs(spread[z])*1000+.012*abs(.450-hs[z])*1000
            viable.append((score,float(spread[z]),float(hs[z]),float(xs[z]),float(pe[z]),
                           float(initial[z]),*profile[z,1:].tolist(),span))
    viable.sort()
    return viable


def expand(d,spec,count=121):
    score,sp,he,xe,pe,xi,bx,cx,bp,cp,_=spec
    t=np.linspace(0,1,count); f=4*t*(1-t)
    h=.8+(he-.8)*t
    x=xi+(xe-xi)*t+f*.13*bx+f*(2*t-1)*.09*cx
    pitch=pe*t+f*.23*bp+f*(2*t-1)*.17*cp
    q,gap,ok,g,com=batch_poses(d,h,x,pitch,sp)
    return q,h,x,pitch,gap,(ok.all() and gap.min()>=-1e-7 and abs(g-k.BASE_ANGLES).max()<=d.phi_limit+1e-6)


def continuation(states):
    # At a common fixed pose, convex interpolation of two contact force
    # solutions proves continuous load transfer on the exact E/W manifold.
    ed=states[-1]
    out=[(ed,0.)]
    for i,t in enumerate(np.linspace(0,1,21)[1:],1):
        out.append((ed,TARGET*t))
    return out


def select_trace(d,trials,model='F2',half=.09,offset=0.,cap=20.,reserve=0.,limit=180):
    # Use a coarse force solve on promising, diverse paths before rechecking all poses.
    considered=[]
    shortlist=[]
    for spec in trials[:limit]:
        _,_,_,_,_,ok=expand(d,spec,13)
        if ok:
            shortlist.append(spec)
    for spec in shortlist:
        q,h,x,pitch,_,ok=expand(d,spec,13)
        if not ok:
            continue
        all_states=[prepare(d,a,b) for a,b in zip(q,pitch)]
        a=contact_lp(all_states[-1],model,half,offset,cap,wheel_force=(0,0),reserve=reserve)
        b=contact_lp(all_states[-1],model,half,offset,cap,wheel_force=(TARGET,0),reserve=reserve)
        if not (a and b):
            continue
        result=[contact_lp(state,model,half,offset,cap,wheel_force=(0,0),reserve=reserve) for state in all_states[:-1]]
        if all(result):
            need=max([a['load_max'],b['load_max'],*(ax['load_max'] for ax in result)])
            considered.append((need,spec))
    return sorted(considered)


def prepared_trace(d,spec,count=161):
    q,h,x,pitch,_,ok=expand(d,spec,count)
    if not ok:
        return None
    if min(m.kinematic_clearance(d,qi) for qi in q)<0:
        return None
    return [prepare(d,a,b) for a,b in zip(q,pitch)]


def replay_prepared(init,half,offset,model='F2',cap=20.,reserve=0.,spring=None,half_width=.05):
    if not init:
        return None
    opts=dict(reserve=reserve,spring=spring,half_width=half_width)
    lp=[contact_lp(x,model,half,offset,cap,wheel_force=(0.,0.),**opts) for x in init]
    endpoint=contact_lp(init[-1],model,half,offset,cap,wheel_force=(TARGET,0.),**opts)
    if not all(lp) or endpoint is None:
        return None
    # At the fixed seated pose the contact-force inequalities are convex.
    # Interpolate the two admissible endpoint force distributions explicitly.
    start=lp[-1]
    for _,value in continuation(init)[1:]:
        t=value/TARGET
        frame=dict(start)
        for key in ('force','ankle','motors'):
            frame[key]=(1-t)*start[key]+t*endpoint[key]
        nz=frame['force'][:,0,2,None]
        weighted=((1-t)*np.nan_to_num(start['cop'])*start['force'][:,0,2,None]
                    +t*np.nan_to_num(endpoint['cop'])*endpoint['force'][:,0,2,None])
        frame['cop']=np.divide(weighted,nz,out=np.full_like(weighted,np.nan),where=nz>1e-7)
        frame['load_max']=float(abs(frame['ankle'][:,1]).max())
        frame['friction']=m.MU*frame['force'][...,2]-np.linalg.norm(frame['force'][...,:2],axis=-1)
        lp.append(frame)
    return init,lp


def replay(d,spec,half,offset,model='F2',cap=20.,reserve=0.,count=161):
    return replay_prepared(prepared_trace(d,spec,count),half,offset,model,cap,reserve)


def evaluate_best(d,trials):
    # Capturing zero and partial weight at exactly the same geometry permits a
    # continuous force redistribution, including a convex interpolation witness.
    base=select_trace(d,trials,limit=170,reserve=.003)
    selected=[]
    for score,spec in base[:4]:
        sol=replay(d,spec,.09,0.,reserve=.003)
        if sol is not None:
            selected.append((max(x['load_max'] for x in sol[1]),spec))
    return sorted(selected)


def locked_trial(d):
    """Try engaging at stand, with one locked foot and the opposite foot free."""
    blocks=list(first_contact_states(d.row,'W',np.arange(385.,701.,4.),np.arange(-24.,25.,2.),d.phi_limit))
    if not blocks:
        return dict(tested=0,kinematic=0,balanced=0)
    endpoints=np.concatenate(blocks)
    ce=d.lengths[2]
    oc=d.lengths[0]
    count=0; physical=0; first=None
    samples=[]
    for event in endpoints[::max(1,len(endpoints)//90)]:
        h0=event[0]/1000
        t=np.linspace(0,1,51)
        hz=.8+(h0-.8)*t
        required_sine=(.05-d.radius)/((1-d.wheel_ratio)*ce)
        # Same world CPE tilt, constant locked angle and fixed level sole.
        for cs in (np.sqrt(1-required_sine**2),-np.sqrt(1-required_sine**2)):
            z=.05-hz-ce*required_sine
            if max(abs(z))>=oc or abs(event[2]/1000-(-np.sqrt(oc**2-z[-1]**2)+ce*cs))>1e-7:
                continue
            x=-np.sqrt(oc**2-z*z)+ce*cs
            for spread in np.linspace(-.46,.46,17):
                count+=1
                pi=np.deg2rad(event[1])*t
                q,gap,ok,g,_=batch_poses(d,hz,x-spread/2,pi,spread)
                if ok.all() and gap.min()>=-1e-7 and abs(g-k.BASE_ANGLES).max()<=d.phi_limit:
                    physical+=1; samples.append((abs(spread),q,pi))
    passed=0
    for spread,q,pitch in sorted(samples,key=lambda i:i[0])[:50]:
        state=prepare(d,q[0],pitch[0])
        lock=(state['angle'][0],None)
        prep=[prepare(d,qi,pi,lock=lock) for qi,pi in zip(q,pitch)]
        result=replay_prepared(prep,.09,0.,'F3',reserve=.003)
        if result:
            passed+=1
            if first is None:
                first=dict(stance_spacing_mm=spread*1000,angle_deg=float(np.rad2deg(lock[0])))
    return dict(tested=count,kinematic=physical,balanced=passed,witness=first)


def lock_comparison(init,half,offset,reserve=.003):
    out={}
    for indices,label in (((0,),'left'),((1,),'right'),((0,1),'both')):
        locked=np.array(init[-1]['angle'])
        lock=[locked[i] if i in indices else None for i in range(2)]
        end=dict(init[-1],lock=lock)
        a=contact_lp(end,'F3',half,offset,wheel_force=(0.,0.),reserve=reserve)
        b=contact_lp(end,'F3',half,offset,wheel_force=(TARGET,0.),reserve=reserve)
        way=bool(a and b)
        out[label]=dict(target_reachable=way,sole_lock_angle_deg=[float(np.rad2deg(v)) if v is not None else None for v in lock],
                        max_ankle_Nm=max(a['load_max'],b['load_max']) if way else None)
    return out


def n0524_gap(d,trials):
    best=[]
    for spec in trials[:45]:
        q,_,_,pitch,_,_=expand(d,spec,13)
        end=prepare(d,q[-1],pitch[-1])
        for half in (.09,.135,.25,.40,.60):
            a=contact_lp(end,'F2',half,0.,150.,wheel_force=(0.,0.),minimum_joint=True)
            if a:
                best.append(dict(half_mm=half*1000,ankle_Nm=a['load_max'],
                                 joint_Nm=float(abs(a['motors']).max()),E_x_mm=end['xyz'][:,3,0].tolist(),
                                 COM_x_mm=float(end['com'][0]*1000),h_mm=a['height']*1000))
                break
    return sorted(best,key=lambda t:(t['half_mm'],t['ankle_Nm']))[:5]


def stats(sol):
    if sol is None:
        return None
    init,tail=sol
    mu=np.array([x['friction'][:,:2] for x in tail])
    cop=np.array([x['cop'] for x in tail])
    mom=np.array([x['ankle'] for x in tail])
    angles=np.rad2deg(np.array([x['angle'] for x in tail]))
    largest=np.max(abs(np.array([x['motors'] for x in tail])),axis=0)
    both=np.array([x['force'][:,0,2] for x in tail])
    return dict(pitch_peak_Nm=max(x['load_max'] for x in tail),
                ankle_xyz_abs_max_Nm=np.max(abs(mom),axis=(0,1)).tolist(),
                joint_max_Nm=float(largest.max()),angle_ranges_deg=np.stack((angles.min(axis=0),angles.max(axis=0)),axis=1).tolist(),
                cop_x_limits_from_E_mm=(1000*np.nanmin(cop[:,:,0]),1000*np.nanmax(cop[:,:,0])),
                max_normal_load_N=float(both.max()),min_feet_normal_N=float(both.min()),
                max_sole_tangent_N=float(max(np.linalg.norm(x['force'][:,0,:2],axis=1).max() for x in tail)),
                min_loaded_foot_friction_N=float(mu[:,:,0].min()),
                wheel_N=float(tail[-1]['force'][0,1,2]),h_touch_mm=1000*tail[len(init)-1]['height'],
                approach_samples=len(init),load_samples=len(tail)-len(init))


def tighter_screen(d,profile):
    near=profile.copy()
    ce=d.lengths[2]
    s=(.05-d.radius)/((1-d.wheel_ratio)*ce)
    z=.05-.450-ce*s
    near[2]=.45
    near[3]=-np.sqrt(d.lengths[0]**2-z*z)+ce*np.sqrt(1-s*s)-near[1]/2
    return near


def relaxed_endpoints(d,trials):
    # F0/F1 exact necessary sagittal conditions; tangential forces at equal E heights cancel.
    gx=[]
    for i in range(0,len(trials),512):
        arr=np.array(trials[i:i+512])
        _,_,_,_,com=batch_poses(d,arr[:,2],arr[:,3],arr[:,4],arr[:,1])
        lo=arr[:,3]-abs(arr[:,1])/2; hi=arr[:,3]+abs(arr[:,1])/2
        gx.extend(np.maximum(lo-com,com-hi).tolist())
    lower=max(0,min(gx)) if gx else None
    return dict(optimistic_missing_rearward_contact_mm=float(1000*lower),
                optimistic_per_foot_pitch_lower_bound_Nm=float(MASS*m.G*lower/2),
                paths=len(gx))


def analytic_spring(init,sol,half,offset):
    ang=[]; moment=[]
    for z in sol[1]:
        ang.extend(z['angle'].tolist())
        moment.extend((-z['ankle'][:,1]).tolist())
    a,b=np.polyfit(ang,moment,1)
    err=np.array(moment)-(a*np.array(ang)+b)
    replay=replay_prepared(init,half,offset,cap=20.,reserve=.003,spring=(a,b))
    end=sol[1][len(init)-1:]; start=end[0]; last=end[-1]
    return dict(slope_Nm_per_rad=float(a),zero_deg=float(np.rad2deg(-b/a)),
                rms_fit_error_Nm=float(np.linalg.norm(err)/np.sqrt(len(err))),
                fit_replay_fully_feasible=bool(replay),
                required_balanced_moment_change_at_same_pose_Nm=(last['ankle'][:,1]-start['ankle'][:,1]).tolist())


def spring_feasible(init,half=.09,offset=0.,fixed_pitch=True,one_spring=False,all_frames=True,
                    max_neutral_abs=None, sample_stride=8):
    """Fit a single-valued affine pitch moment simultaneously with mutually feasible reactions."""
    states=init[::sample_stride] if all_frames else []
    states=states+[init[-1],init[-1]]
    A=[]; v=[]; E=[]; w=[]; limits=[]; pitch_blocks=[]
    for i,st in enumerate(states):
        cap=20.
        wheel=TARGET if i==len(states)-1 else 0.
        a,b,c,e,bounds,ank=contact_lp(st,'F2',half,offset,cap,wheel_force=(wheel,0.),reserve=.003,matrix=True)
        A.append(a); v.extend(b); E.append(c); w.extend(e); limits.extend(bounds)
        pitch_blocks.append(ank)
    A=block_diag(A,format='csr')
    E=block_diag(E,format='csr')
    P=block_diag(pitch_blocks,format='csr')
    rows=2*len(states); columns=2 if one_spring else 4
    coefficients=np.zeros((rows,columns))
    for i,state in enumerate(states):
        for leg in range(2):
            ix=0 if one_spring else 2*leg
            coefficients[2*i+leg,ix:ix+2]=[-state['angle'][leg],-1.]
    lower_k=0. if fixed_pitch else None
    B=[(lower_k,None),(None,None)]*(columns//2)
    inequality=hstack((A,csr_matrix((A.shape[0],columns))))
    if max_neutral_abs is not None:
        bound=np.zeros((columns,A.shape[1]+columns))
        for j in range(columns//2):
            bound[2*j:2*j+2,A.shape[1]+2*j:A.shape[1]+2*j+2]=[
                [-max_neutral_abs,1.],[-max_neutral_abs,-1.]]
        inequality=vstack((inequality,csr_matrix(bound)),format='csr')
        v.extend([0.]*columns)
    sol=linprog(np.zeros(A.shape[1]+columns),A_ub=inequality,b_ub=v,
               A_eq=vstack((hstack((E,csr_matrix((E.shape[0],columns)))),hstack((P,csr_matrix(coefficients))))),
               b_eq=np.r_[w,np.zeros(rows)],bounds=limits+B,method='highs')
    return dict(feasible=bool(sol.success),coefficients=sol.x[-columns:].tolist() if sol.success else None,
                sampled_states=len(states))


def write_csv(path,sol):
    data=sol[1]
    states=sol[0]
    labels=['phase','progress','O_mm','pitch_deg','roll_deg','com_x_mm','com_y_mm']
    columns=[('sole_rel_pitch_deg',1),('sole_moment_xyz_Nm',3),
             ('sole_force_xyz_N',3),('cop_xy_from_E_mm',2),('wheel_force_xyz_N',3),
             ('wheel_gap_mm',1),('aux_gap_mm',1),('sole_friction_margin_N',1),('leg_joint_torque_Nm',4)]
    for leg in ('L','R'):
        for metric,n in columns:
            labels.extend(f'{leg}_{metric}_{i+1}' for i in range(n))
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.writer(f); writer.writerow(labels)
        for i,data in enumerate(data):
            state=states[min(i,len(states)-1)]
            row=['approach' if i<len(states)-1 else 'zero_touch' if i==len(states)-1 else 'load_transfer',
                 i,1000*data['height'],np.rad2deg(state['pitch']),np.rad2deg(state['roll']),*data['com'][:2]*1000]
            for leg in range(2):
                row.extend([np.rad2deg(data['angle'][leg]),*data['ankle'][leg],
                            *data['force'][leg,0],*(1000*data['cop'][leg]),*data['force'][leg,1],
                            1000*data['gaps'][leg,1],1000*data['gaps'][leg,2],data['friction'][leg,0],
                            *data['motors'][4*leg:4*leg+4]])
            writer.writerow(row)


def sizing(init):
    """Finite sole grid, with heel-to-toe geometry and 3 mm pressure reserve."""
    result=[]
    # 21 evenly spaced samples and full load transfer, followed by dense replay.
    coarse=init[::8]
    if coarse[-1] is not init[-1]:
        coarse=coarse+[init[-1]]
    for half in HALVES:
        for offset in OFFSETS:
            if abs(offset)>=half-.008:
                continue
            a=contact_lp(init[-1],'F2',half,offset,20.,wheel_force=(0.,0.),reserve=.003)
            b=contact_lp(init[-1],'F2',half,offset,20.,wheel_force=(TARGET,0.),reserve=.003)
            if not (a and b):
                continue
            check=replay_prepared(coarse,half,offset,cap=20.,reserve=.003)
            if check:
                result.append((max(x['load_max'] for x in check[1]),half,offset))
    out=[]
    for half in HALVES:
        ranked=sorted(x for x in result if x[1]==half)
        for need,h,o in ranked[:2]:
            sol=replay_prepared(init,h,o,cap=20.,reserve=.003)
            if sol:
                out.append(dict(length_mm=2000*h,sole_center_from_E_mm=1000*o,
                                pitch_need_Nm=stats(sol)['pitch_peak_Nm']))
                break
    return out


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    report={}
    for name,d in designs().items():
        seed=OUT/f'{name}_路径种子.json'
        trials=json.loads(seed.read_text('utf-8')) if seed.exists() else generate(d)
        if not seed.exists():
            seed.write_text(json.dumps(trials),'utf-8')
        results=dict(geometric_paths=len(trials),candidates_checked=min(125,len(trials)))
        good=select_trace(d,trials,limit=125,reserve=.003)
        results['base_count']=len(good)
        print(name,'candidates',len(trials),'force',len(good),flush=True)
        results['locked_early']=locked_trial(d)
        if not good:
            results['huge_sole_endpoint_bound']=n0524_gap(d,trials)
            results['best_screened_sagittal_peak_mm']=min((x[0]-.012*abs(x[1])*1000-.012*abs(.450-x[2])*1000)
                                                        /(MASS*m.G/2)*1000 for x in trials)
        else:
            validity=[]
            for _,spec in good[:4]:
                init=prepared_trace(d,spec,161)
                out=replay_prepared(init,.09,0.,cap=20.,reserve=.003)
                if out:
                    validity.append((stats(out)['pitch_peak_Nm'],spec,init,out))
            if not validity:
                raise RuntimeError('Dense replay rejected all shortlisted contact paths')
            _,spec,init,sol=min(validity,key=lambda x:x[0])
            results['profile']=spec
            results['base']=stats(sol)
            results['sizing']=sizing(init)
            results['comparison']={}
            for model,cap in [('F0',0.),('F1',0.),*(('F2',v) for v in CAPS[1:])]:
                path=replay_prepared(init,.09,0.,model,cap,reserve=.003)
                results['comparison'][f'{model}_{cap}']=stats(path)
            results['lock_after_approach']=lock_comparison(init,.09,0.)
            results['spring']=analytic_spring(init,sol,.09,0.)
            write_csv(OUT/f'{name}_基准足底需求.csv',sol)
            if results['sizing']:
                best=results['sizing'][0]
                path=replay_prepared(init,best['length_mm']/2000,best['sole_center_from_E_mm']/1000,cap=20.,reserve=.003)
                write_csv(OUT/f'{name}_粗网格偏置足底.csv',path)
            print(name,results['base'],results['sizing'],flush=True)
        report[name]=results
        (OUT/'脚掌需求数值结果.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
