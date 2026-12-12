"""N0372 passive main-wheel suspension with hard travel limits and unilateral contact."""

from dataclasses import asdict, dataclass
from itertools import product
import json

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import ConvexHull

import paraxis_foot_requirements as foot
import paraxis_contact_model as m
import paraxis_contact_paths as paths
import search_footwheel as planar


OUT=m.OUT.parent/'主轮柔顺探索'
G=m.G
K=(2.,3.,4.,6.,8.)
STROKE=(5.,10.,15.,20.,30.)
PRELOAD=(0.,5.,10.)
GUIDES=(-15.,0.,15.)
EXTENSIONS=(0.,8.)
REACH=foot.TARGET
MASS=15.


@dataclass(frozen=True)
class Spring:
    stiffness: float
    stroke: float
    preload: float
    guide_deg: float=0.
    extension: float=0.
    added_kg: float=.15


def profiles():
    a=json.loads((foot.OUT/'脚掌需求数值结果.json').read_text('utf-8'))
    b=json.loads((foot.OUT/'脚掌模型_偏置与被动件复核.json').read_text('utf-8'))
    return {397:a['N0372']['profile'],450:b['profile_450']}, {
          397:tuple(b['spring_397']['coefficients']),
          450:tuple(b['spring_450_shifted']['coefficients'])}


def tag_mass(profile):
    return profile.added_kg*.35


def transform_wheels(raw,profile,at_height):
    """Slider position from wheel/ground complementarity at prescribed body height."""
    angle=np.deg2rad(profile.guide_deg)
    guide=np.sin(angle)*raw['rot'][:,:,0]+np.cos(angle)*raw['rot'][:,:,2]
    v=guide[:,2]
    if np.min(v)<=1e-5:
        return None
    extended=profile.extension/1000
    travel=profile.stroke/1000
    uncompressed=raw['gap'][:,1]+at_height-extended*v
    terrain=np.asarray(raw.get('terrain',np.zeros(2)))
    compression=np.maximum(0.,(terrain-uncompressed)/v)
    if np.any(compression>travel+2e-8):
        return None
    compression=np.minimum(compression,travel)
    displacement=compression-extended
    nominal_w=raw['xyz'][:,4]
    move=displacement[:,None]*guide
    xyz=raw['xyz'].copy()
    xyz[:,4]+=move
    w=raw['w']+move
    patch=[]
    torque=raw['gravity'].copy()
    moving_mass=raw['design'].wheel_mass+tag_mass(profile)
    com=raw['com']+(
        np.sum(profile.added_kg*(nominal_w-raw['chassis_ref'])+moving_mass*move,axis=0)/MASS)
    modes=[]
    for leg in range(2):
        d_u=np.cross(raw['angular'][leg].T,guide[leg]).T
        d_m=d_u*displacement[leg]
        patch.append(raw['patch'][leg]+d_m)
        gravity_j=moving_mass*d_m+profile.added_kg*raw['j'][leg,4]
        torque[leg*4:leg*4+4]+=raw['decode'][leg]@(-G*gravity_j[2])
        force=profile.preload+1000*profile.stiffness*compression[leg]+moving_mass*G*v[leg]
        if uncompressed[leg]-terrain[leg]>3e-7:
            mode='open'
        elif compression[leg]<=2e-8:
            mode='top'
        elif compression[leg]>=travel-2e-8:
            mode='bottom'
        else:
            mode='spring'
        modes.append((guide[leg],mode,force))
    gaps=raw['gap'].copy()
    gaps[:,1]=w[:,2]-terrain
    # For the optional stepped-ground comparison, the contact's moment arm
    # remains at the physical patch, although it has a different ground level.
    return dict(raw,xyz=xyz,w=w,patch=patch,gravity=torque,com=com,gap=gaps),modes,compression,guide


def raw_pose(d,q,pitch,h):
    state=foot.prepare(d,q,pitch)
    if state is None:
        return None
    ch=np.array([-.075*np.sin(pitch),0.,.075*np.cos(pitch)])
    return dict(state,chassis_ref=ch,body_height=h,q=q)


def solve(raw,profile,offset=0.,ankle_spring=None,minimum=None,zero=False,load=None,
          contact_mu=None):
    if profile is None:
        st=dict(raw,gap=raw['gap'].copy())
        st['gap'][:,1]-=raw.get('terrain',0.)
        constraints=None
        comp=np.zeros(2); guide=np.zeros((2,3))
    else:
        x=transform_wheels(raw,profile,raw['body_height'])
        if x is None:
            return None
        st,constraints,comp,guide=x
    if np.min(st['gap']+raw['body_height'])<-2e-7:
        return None
    demand=(minimum or 0.,0.) if minimum else None
    hit=foot.contact_lp(st,'F2',.09,offset,20.,wheel_force=(0.,0.) if zero else load,
                       minimum_joint=True,reserve=.003,spring=ankle_spring,slider=constraints,
                       minimum_wheel=demand,contact_mu=contact_mu)
    if hit is None:
        return None
    hit.update(comp=comp,guide=guide,modes=[it[1] for it in constraints] if constraints else ['rigid']*2,
               profile=profile,raw=st, ankle_spring=ankle_spring,offset=offset)
    return hit


def wheel_clearance(hit):
    d=hit['raw']['design']
    c,dd,p,e,w,a=np.moveaxis(hit['xyz'],-2,0)
    def segment(near,left,right):
        direction=right-left
        ratio=np.clip(np.sum((near-left)*direction,axis=1)/np.sum(direction**2,axis=1),0,1)
        return np.linalg.norm(near-(left+ratio[:,None]*direction),axis=1)
    hips=np.column_stack((np.zeros(2),[-m.TRACK/2,m.TRACK/2],np.zeros(2)))
    # Fixed engine O remains as in the round-three envelope; pitch about y leaves it unchanged.
    inner_c=hips+(c-hips)*(.084562/d.lengths[0])
    inner_d=hips+(dd-hips)*(.084562/d.lengths[1])
    return float(np.min(np.stack([segment(w,dd,p)-d.radius-.007,
        segment(w,inner_c,c)-d.radius-.007,segment(w,inner_d,dd)-d.radius-.007,
        np.linalg.norm(w-hips,axis=1)-d.radius-.053,np.linalg.norm(w-e,axis=1)-d.radius-.05,
        np.linalg.norm(w-a,axis=1)-d.radius-d.aux_radius])))


def path_geometry(d,spec,samples=81):
    q,h,x,pitch,_,ok=foot.expand(d,spec,samples)
    assert ok
    return [raw_pose(d,a,pi,z) for a,pi,z in zip(q,pitch,h)]


def parameter_grid():
    return [Spring(*v) for v in product(K,STROKE,PRELOAD,GUIDES,EXTENSIONS)]


def checks(d,q,pitch):
    dq,_=m.spherical(q,d)
    return np.isfinite(dq).all() and np.max(np.abs(np.rad2deg(dq)))<=d.phi_limit+1e-6 and m.kinematic_clearance(d,q)>=0


def approach_event(d,spec,profile):
    if profile is None or profile.extension==0:
        return 1.,spec[2]

    def gap(progress):
        _,sp,he,xe,pe,xi,bx,cx,bp,cp,_=spec
        t=np.asarray(progress)
        f=4*t*(1-t)
        h=.8+(he-.8)*t
        x=xi+(xe-xi)*t+f*.13*bx+f*(2*t-1)*.09*cx
        pitch=pe*t+f*.23*bp+f*(2*t-1)*.17*cp
        q,_,ok,_,_=foot.batch_poses(d,h,x,pitch,sp)
        _,_,_,w,_,_,rot=foot.frames(d,q,pitch,0.)
        angle=np.deg2rad(profile.guide_deg)
        v=np.sin(angle)*rot[:,2,0]+np.cos(angle)*rot[:,2,2]
        return (w[:,2]+h-profile.extension/1000*v).min(),h
    t=brentq(lambda z:gap(z)[0],0.,1.,xtol=2e-10)
    return t,gap(t)[1]


def precise_approach_pose(d,spec,t):
    _,sp,he,xe,pe,xi,bx,cx,bp,cp,_=spec
    f=4*t*(1-t)
    h=.8+(he-.8)*t
    x=xi+(xe-xi)*t+f*.13*bx+f*(2*t-1)*.09*cx
    pitch=pe*t+f*.23*bp+f*(2*t-1)*.17*cp
    q,_,ok,_,_=foot.batch_poses(d,np.asarray(h),np.asarray(x),np.asarray(pitch),sp)
    return raw_pose(d,q,pitch,h) if ok else None


def continue_geometry(d,spec,depth=0.,shift=0.,pitch_add=0.,samples=51):
    t=np.linspace(0,1,samples)
    h=spec[2]-depth*t
    x=spec[3]+shift*t
    pi=spec[4]+pitch_add*t
    q,gap,ok,gamma,_=foot.batch_poses(d,h,x,pi,spec[1])
    if not ok.all() or abs(gamma-planar.BASE_ANGLES).max()>d.phi_limit:
        return None
    if any(not checks(d,j,a) for j,a in zip(q,pi)):
        return None
    return [raw_pose(d,j,p,z) for j,p,z in zip(q,pi,h)]


def choose_continuation(d,spec,profile,offset=0.,ankle_spring=None):
    candidates=[]
    for depth in np.arange(0.,.063,.003):
        for shift in (0.,-.018,.018,-.035,.035):
            for angle in (0.,-4.,4.):
                p=continue_geometry(d,spec,depth,shift,np.deg2rad(angle),samples=2)
                if not p:
                    continue
                out=solve(p[-1],profile,offset,ankle_spring,minimum=REACH)
                if out and np.max(np.abs(out['motors']))<=m.RATED and out['modes'][0]=='spring' and wheel_clearance(out)>=0:
                    peak=float(abs(out['motors']).max())
                    candidates.append((depth+.30*abs(shift)+.001*abs(angle),depth,shift,angle,peak))
        if candidates and depth>min(x[1] for x in candidates)+.015:
            break
    for _,depth,shift,angle,_ in sorted(candidates)[:60]:
        raw=continue_geometry(d,spec,depth,shift,np.deg2rad(angle),samples=51)
        before=[solve(x,profile,offset,ankle_spring,minimum=REACH if i==50 else None) for i,x in enumerate(raw)]
        if all(x and max(abs(x['motors']))<=m.RATED and wheel_clearance(x)>=0 for x in before):
            return dict(depth_mm=1000*depth,shift_mm=1000*shift,pitch_change_deg=angle),before
    return None


def metrics(hit):
    normal=hit['force'][...,2]
    tang=np.linalg.norm(hit['force'][...,:2],axis=-1)
    built=np.divide(tang,m.MU*normal,where=normal>1e-6,out=np.full_like(normal,np.nan))
    cog=hit['cop']
    margin=np.min(np.minimum(.09-abs(cog[:,0]-hit['offset']),.05-abs(cog[:,1]))) if np.isfinite(cog).all() else None
    return dict(peak_joint_Nm=float(abs(hit['motors']).max()),
                peak_ankle_Nm=float(abs(hit['ankle'][:,1]).max()),
                cop_margin_mm=1000*margin if margin is not None else None,
                friction_util=float(np.nanmax(built)) if np.isfinite(built).any() else None,
                wheel_friction_util=float(built[0,1]) if np.isfinite(built[0,1]) else None,
                L_wheel_N=float(normal[0,1]),R_wheel_N=float(normal[1,1]),
                compression_L_mm=1000*float(hit['comp'][0]),compression_R_mm=1000*float(hit['comp'][1]),
                mode_L=hit['modes'][0],mode_R=hit['modes'][1])


def select(d,spec,profile,raws,offset=0.,ankle_spring=None):
    result=[]
    for sample in raws:
        out=solve(sample,profile,offset,ankle_spring)
        if out is None or abs(out['motors']).max()>m.RATED or wheel_clearance(out)<0:
            return None
        result.append(out)
    return result


def fixed_pose_capacity(raw,config,offset=0.,ankle_spring=None):
    a=transform_wheels(raw,config,raw['body_height'])
    if a is None:
        return None
    st,mode,s,g=a
    hit=foot.contact_lp(st,'F2',.09,offset,20.,reserve=.003,spring=ankle_spring,slider=mode,
                       wheel_bias=(1.,0.))
    if hit and abs(hit['motors']).max()<=m.RATED+1e-7:
        return float(hit['force'][0,1,2])
    return None


def terminal_state(d,config):
    """Trim both wheel/aux contacts at H=450, with pure vertical reactions."""
    pitch=np.deg2rad(d.row[9])
    height=.450
    ce=d.lengths[2]
    aw,bw=d.caster_offset
    pose_angles=np.deg2rad(d.row[13:15])
    q0=m.orientations(np.tile(pose_angles,(2,1)))
    raw0=raw_pose(d,q0,pitch,height)
    tilt0=raw0['angle'][0]
    def state(tilt):
        z=d.aux_radius-height-aw*np.sin(tilt)-bw*np.cos(tilt)
        q,valid=paths.solve_flat(d,np.array([z,tilt]),pitch)
        if not valid:
            return None
        q=m.orientations(np.tile(q,(2,1)))
        if not checks(d,q,pitch):
            return None
        return raw_pose(d,q,pitch,height)
    if config is None:
        g=raw0
    else:
        angle=np.deg2rad(config.guide_deg)
        def eq(delta):
            r=state(tilt0+delta)
            if r is None:
                return np.nan
            v=np.sin(angle)*r['rot'][0,2,0]+np.cos(angle)*r['rot'][0,2,2]
            s=config.extension/1000-(r['w'][0,2]+height)/v
            x=r['w'][0,0]+(s-config.extension/1000)*(np.sin(angle)*r['rot'][0,0,0]+np.cos(angle)*r['rot'][0,0,2])
            mw=d.wheel_mass+tag_mass(config)
            com=(r['com'][0]+2*(config.added_kg*(r['xyz'][0,4,0]-r['chassis_ref'][0])
                               +mw*(x-r['w'][0,0]))/MASS)
            nw=MASS*G/2*(com-r['a'][0,0])/(x-r['a'][0,0])
            return nw*v-config.preload-1000*config.stiffness*s-mw*G*v
        grid=np.deg2rad(np.linspace(-12,12,99))
        v=[eq(t) for t in grid]
        solutions=[]
        for a,b,fa,fb in zip(grid[:-1],grid[1:],v[:-1],v[1:]):
            if not (np.isfinite(fa) and np.isfinite(fb)) or fa*fb>0:
                continue
            angle_trim=brentq(eq,a,b,xtol=1e-12)
            raw=state(tilt0+angle_trim)
            trans=transform_wheels(raw,config,height)
            if trans and all(x[1]=='spring' for x in trans[1]):
                solutions.append((abs(angle_trim),raw))
        if not solutions:
            return None
        g=min(solutions,key=lambda x:x[0])[1]
    solved=solve(g,config)
    if not solved or (solved['gaps'][:,0]*1000).min()<20. or wheel_clearance(solved)<0:
        return None
    st=solved['raw']
    contacts=np.vstack((st['w'][:,:2],st['a'][:,:2]))
    eq=ConvexHull(contacts).equations
    margin=float(np.min(-(eq[:,:2]@st['com'][:2]+eq[:,2])))
    return dict(trim_deg=float(np.rad2deg(g['angle'][0]-tilt0)),
                foot_gap_mm=float((solved['gaps'][:,0]*1000).min()),margin_mm=1000*margin,
                main_load_share=float(np.sum(solved['force'][:,1,2])/(MASS*G)),
                wheel_profile=None if config is None else asdict(config),**metrics(solved)),g


def stepped_check(raw,config,steps=(-8.,-5.,-2.,0.,2.,5.,8.)):
    ans=[]
    for step in steps:
        r=dict(raw,terrain=np.array([step/1000,0.]))
        a=solve(r,config)
        mm=metrics(a) if a is not None else {}
        ans.append(dict(step_left_mm=step,static_balance=bool(a and max(abs(a['motors']))<=m.RATED),
                        left_contact=bool(a and a['force'][0,1,2]>1e-4),
                        right_contact=bool(a and a['force'][1,1,2]>1e-4),**mm))
    return ans


def endpoint_options(d,spec):
    opts=[]
    for depth,shift,angle in product((0.,.006,.012,.018,.027,.039,.054),
                                     (0.,-.018,.018,.035), (0.,4.,-4.)):
        path=continue_geometry(d,spec,depth,shift,np.deg2rad(angle),2)
        if path:
            opts.append((depth+.30*abs(shift)+.001*abs(angle),depth,shift,angle,path[-1]))
    return sorted(opts,key=lambda x:x[0])


def numerical_plan(d,spec,raws,params,offset,spring,opts):
    base_end=raws[-1]
    cap=fixed_pose_capacity(base_end,params,offset,spring)
    result=dict(fixed_pose_max_wheel_N=cap,reached=False)
    geom=None
    end=None
    for _,depth,shift,angle,state in opts:
        move=transform_wheels(state,params,state['body_height'])
        if move is None or move[1][0][1]!='spring':
            continue
        vector,_,force=move[1][0]
        # Upper bound from the octagonal contact force and torque-over-friction geometry.
        if force<REACH*(vector[2]-m.MU*np.linalg.norm(vector[:2])):
            continue
        end=solve(state,params,offset,spring,load=(REACH,0.))
        if end is not None and abs(end['motors']).max()<=m.RATED and wheel_clearance(end)>=0:
            geom=(depth,shift,angle)
            break
    if geom is None:
        return result
    sag=select(d,spec,params,raws[::5],offset,spring)
    if sag is None:
        return result
    depth,shift,angle=geom
    new_path=continue_geometry(d,spec,depth,shift,np.deg2rad(angle),11)
    part=select(d,spec,params,new_path,offset,spring) if new_path is not None else None
    if part is None:
        return result
    t,h=approach_event(d,spec,params)
    return dict(fixed_pose_max_wheel_N=cap,reached=True,touch_mm=1000*h,progress=t,depth_mm=1000*depth,
                shift_mm=1000*shift,pitch_change_deg=angle,endpoint=metrics(end),
                max_joint_rough_Nm=max(x['peak_joint_Nm'] for x in map(metrics,(*sag,*part,end))))


def compute_path(d,spec,profile,offset,spring,witness):
    approach=path_geometry(d,spec,81)
    additional=continue_geometry(d,spec,witness['depth_mm']/1000,witness['shift_mm']/1000,
                                 np.deg2rad(witness['pitch_change_deg']),61)
    if additional is None:
        return None
    states=approach+additional[1:]
    data=select(d,spec,profile,states,offset,spring)
    endpoint=solve(states[-1],profile,offset,spring,load=(REACH,0.))
    if not data or endpoint is None or abs(endpoint['motors']).max()>m.RATED:
        return None
    data[-1]=endpoint
    return data


def optimized_force_path(d,spec,profile,offset,spring,witness):
    """Bound the wheel load, then choose a smooth admissible load branch."""
    raw=path_geometry(d,spec,81)
    t,h=approach_event(d,spec,profile)
    i=int(np.ceil(80*t))
    j=81 if t>=1.-1e-10 else i
    touch=precise_approach_pose(d,spec,t)
    coarse=raw[:j]+[touch]*20+raw[j:]
    added=continue_geometry(d,spec,witness['depth_mm']/1000,witness['shift_mm']/1000,
                             np.deg2rad(witness['pitch_change_deg']),61)
    if added is None:
        return None
    states=coarse+added[1:]
    intervals=[]
    for state in states:
        a=transform_wheels(state,profile,state['body_height'])
        if a is None:
            return None
        st,modes,_,_=a
        fs=[foot.contact_lp(st,'F2',.09,offset,20.,reserve=.003,spring=spring,slider=modes,
                            wheel_bias=(direction,0.),wheel_only_opt=True) for direction in (-1.,1.)]
        if not all(fs):
            return None
        intervals.append([max(0.,x['force'][0,1,2]) for x in fs])
    intervals=np.asarray(intervals)
    if not intervals[-1,0]-1e-7<=REACH<=intervals[-1,1]+1e-7:
        return None
    intervals[-1]=[REACH,REACH]
    def reachable(step):
        arr=intervals.copy()
        for i in range(len(arr)-2,-1,-1):
            arr[i,0]=max(arr[i,0],arr[i+1,0]-step)
            arr[i,1]=min(arr[i,1],arr[i+1,1]+step)
            if arr[i,0]>arr[i,1]+1e-8:
                return None
        return arr
    lo=0.; hi=150.
    for _ in range(19):
        mid=(lo+hi)/2
        if reachable(mid) is None:
            lo=mid
        else:
            hi=mid
    space=reachable(hi+1e-6)
    forces=[]
    value=0.
    for low,high in space:
        value=np.clip(value,low,high)
        forces.append(value)
    result=[solve(st,profile,offset,spring,load=(value,0.)) for st,value in zip(states,forces)]
    if not all(x and max(abs(x['motors']))<=m.RATED+1e-7 and wheel_clearance(x)>=0 for x in result):
        return None
    return result


def rigid_path(d,spec,offset,spring):
    raw=path_geometry(d,spec)
    approach=[solve(x,None,offset,spring,zero=True) for x in raw]
    transfer=[solve(raw[-1],None,offset,spring,load=(v,0.)) for v in np.linspace(0.,REACH,61)[1:]]
    assert all(approach+transfer)
    return approach+transfer


def min_mu(raw,cfg,offset,ankle,load):
    lo=0.; hi=.55
    zero=solve(raw,cfg,offset,ankle,load=load,contact_mu=lo)
    if zero is not None and abs(zero['motors']).max()<=m.RATED:
        return 0.
    for _ in range(12):
        mid=(lo+hi)/2
        x=solve(raw,cfg,offset,ankle,load=load,contact_mu=mid)
        if x and abs(x['motors']).max()<=m.RATED:
            hi=mid
        else:
            lo=mid
    return hi


def data_rows(hits):
    for i,hit in enumerate(hits):
        raw=hit['raw']
        row=dict(sample=i,O_height_mm=1000*hit['height'],pitch_deg=np.rad2deg(raw['pitch']),
                 rel_foot_L_deg=np.rad2deg(raw['angle'][0]),rel_foot_R_deg=np.rad2deg(raw['angle'][1]),
                 wheel_gap_L_mm=1000*hit['gaps'][0,1],wheel_gap_R_mm=1000*hit['gaps'][1,1],
                 min_deformed_wheel_clearance_mm=1000*wheel_clearance(hit),**metrics(hit))
        for leg in range(2):
            for j,s in enumerate('xyz'):
                row[f'foot_{"LR"[leg]}_force_{s}_N']=hit['force'][leg,0,j]
                row[f'foot_{"LR"[leg]}_moment_{s}_Nm']=hit['ankle'][leg,j]
                row[f'wheel_{"LR"[leg]}_force_{s}_N']=hit['force'][leg,1,j]
            for j,s in enumerate('xy'):
                row[f'foot_{"LR"[leg]}_cop_{s}_mm']=1000*hit['cop'][leg,j]
        row.update({f'motor_{i+1}_Nm':v for i,v in enumerate(hit['motors'])})
        yield row


def posture_check(raws):
    result={}
    for kind in ('ground','body'):
        data=[]
        for state in raws:
            ref=0. if kind=='ground' else state['pitch']
            z_offset=.09*abs(np.sin(ref))+.05*(np.cos(ref)-1)
            correct=foot.contact_lp(state,'F2',.09,0.,20.,minimum_joint=True,
                                   wheel_force=(0.,0.),foot_reference=ref)
            data.append(dict(pitch_deg=np.rad2deg(ref),toe_heel_gap_mm=180*abs(np.sin(ref)),
                             body_change_mm=1000*z_offset,
                             held_at_reference=bool(correct and abs(correct['motors']).max()<=m.RATED)))
        result[kind]=data
    return result


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    design=foot.designs()['N0372']
    specs,springs=profiles()
    report={}
    for h,spec in specs.items():
        opts=endpoint_options(design,spec)
        raw=path_geometry(design,spec)
        traces={}
        table=[]
        for label,offset,spring in (('F2',0.,None),('扭簧',0. if h==397 else -.06,springs[h])):
            base=rigid_path(design,spec,offset,spring)
            traces[label]=dict(rigid=list(data_rows(base)),preserved_foot_spring=spring)
            m.r2.csv_rows(OUT/f'{h}mm_{label}_刚性轨迹.csv',traces[label]['rigid'])
            shortlisted=[]
            for profile in parameter_grid():
                out=numerical_plan(design,spec,raw,profile,offset,spring,opts)
                # The same columns are written for failed and successful cases.
                row=dict(hypothesis=label,**asdict(profile),reached=out['reached'],
                         fixed_pose_max_wheel_N=out['fixed_pose_max_wheel_N'])
                row.update({x:out.get(x) for x in ('touch_mm','progress','depth_mm','shift_mm','pitch_change_deg','max_joint_rough_Nm')})
                row.update({x:out.get('endpoint',{}).get(x) for x in metrics(base[-1])})
                table.append(row)
                if out['reached']:
                    shortlisted.append((profile,out))
            print(h,label,'coarse witnesses',len(shortlisted),flush=True)
            options=[]
            for exact in (
                lambda c:c[1]['max_joint_rough_Nm']+.015*c[0].stroke,
                lambda c:c[1]['endpoint']['friction_util']+.02*c[0].extension,
                lambda c:c[0].extension+5*(c[0].preload!=0)+.05*c[0].stroke,
            ):
                options.extend(sorted(shortlisted,key=exact)[:5])
            preferred=[(p,x) for p,x in shortlisted if p.stiffness in (3.,4.) and p.extension==0 and p.preload<=5. and p.guide_deg==0.]
            options.extend(preferred)
            witnesses=[]
            for profile,result in dict(options).items():
                history=compute_path(design,spec,profile,offset,spring,result)
                if history:
                    endpoint=history[-1]
                    result=dict(result,spring=asdict(profile))
                    # Recompute that metric using the original, unshifted pose.
                    q=endpoint['raw']['q']; pitch=endpoint['raw']['pitch']; height=endpoint['raw']['body_height']
                    clean=raw_pose(design,q,pitch,height)
                    result['min_mu_at_29N']=min_mu(clean,profile,offset,spring,(REACH,0.))
                    result['full_max_joint_Nm']=max(metrics(x)['peak_joint_Nm'] for x in history)
                    result['full_min_CoP_margin_mm']=min(metrics(x)['cop_margin_mm'] for x in history if metrics(x)['cop_margin_mm'] is not None)
                    result['maximum_loading_step_N']=float(np.max(np.abs(np.diff([metrics(x)['L_wheel_N'] for x in history]))))
                    witnesses.append((profile,result,history))
            traces[label].pop('rigid')
            traces[label]['rigid_summary']=dict(start=metrics(base[0]),end=metrics(base[-1]),
                peak_joint_Nm=max(metrics(x)['peak_joint_Nm'] for x in base),
                min_mu_at_29N=min_mu(raw[-1],None,offset,spring,(REACH,0.)))
            traces[label]['screened_passes']=len(shortlisted)
            traces[label]['dense_passes']=len(witnesses)
            traces[label]['witnesses']=[x[1] for x in witnesses]
            if witnesses:
                force_comparison=sorted(witnesses,key=lambda x:(x[1]['min_mu_at_29N'],x[1]['full_max_joint_Nm']))
                chosen=force_comparison[0]
                smooth=optimized_force_path(design,spec,chosen[0],offset,spring,chosen[1])
                out=smooth if smooth is not None else chosen[2]
                m.r2.csv_rows(OUT/f'{h}mm_{label}_弹性轨迹.csv',list(data_rows(out)))
                traces[label]['published']=chosen[1]
                traces[label]['published']['smooth_load_checked']=smooth is not None
                traces[label]['published']['smooth_max_load_step_N']=float(np.max(np.abs(np.diff([metrics(x)['L_wheel_N'] for x in out]))))
                traces[label]['published']['smooth_peak_joint_Nm']=max(metrics(x)['peak_joint_Nm'] for x in out)
        m.r2.csv_rows(OUT/f'{h}mm_参数筛选.csv',table)
        report[str(h)]=traces
        report[str(h)]['mechanical_reference']=posture_check(raw)
        (OUT/'主轮柔顺筛选汇总.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
