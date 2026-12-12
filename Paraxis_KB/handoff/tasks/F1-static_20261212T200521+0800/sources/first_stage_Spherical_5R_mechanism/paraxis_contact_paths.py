"""Sample two-leg contact paths with a common height, pitch, roll and load balance."""

import csv
import json
from dataclasses import replace
from itertools import combinations, groupby

import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc

import paraxis_contact_model as m
import search_footwheel as k
from screen_planar_stance import intersect_from_origin


MASS=15.
NAMES=('N0524','N0372','B3','N0049','B2','B5')
FIXED_LIMITS={'B2':20.,'B5':20.,'N0049':30.}
SECONDS=12.


def read_designs():
    raw=json.loads((m.r2.OUT/'几何与快速力矩筛选.json').read_text('utf-8'))
    designs={}
    for name in NAMES:
        row=np.array(next(a['row'] for a in raw if a['name']==name))
        d=m.Design(name,row,phi_limit=FIXED_LIMITS.get(name,40.))
        if abs(row[7]-450)>1e-7:
            pitch=np.deg2rad(row[9])
            c_z,tilt=flat_controls(d,np.deg2rad(row[13:15]),pitch)
            phase,regular=solve_flat(d,np.array([c_z+(row[7]-450)/1000,tilt]),pitch)
            if not regular:
                raise ValueError(f'{name} cannot maintain both wheel contacts at 450 mm')
            row[7]=450.
            row[13:15]=np.rad2deg(phase)
        designs[name]=d
    return designs


def standing(d,mass):
    def pose(x):
        p,ok=k.inverse(d.row[:10],np.array([x,-750.]))
        q=m.orientations(np.deg2rad(np.tile([k.azimuth(p[0]),k.azimuth(p[1])],(2,1))))
        xyz,_,hips,*_=m.positions(d,q,0.,0.)
        return q,x/1000-m.mass_state(d,xyz,hips,0.,0.,mass)[0][0],ok
    x=brentq(lambda x:pose(x)[1],-125,0,xtol=1e-9)
    return pose(x)[0],x


def flat_controls(d,phi,pitch):
    p,_,_=m.leg_geometry(d,m.orientations(np.asarray(phi)[None,:]))
    c,_,_,e,*_=p[0]
    u=e-c
    return np.array([c[0]*np.sin(pitch)+c[2]*np.cos(pitch),np.arctan2(u[2],u[0])+pitch])


def solve_flat(d,controls,pitch):
    """Use C vertical position and CPE orientation, with closed linkage IK."""
    z,tilt=np.moveaxis(controls,-1,0)
    oc,od,ce,pd=d.lengths
    good=abs(z)<oc
    cw=np.stack((-np.sqrt(np.maximum(oc**2-z*z,0)),z),axis=-1)
    end=cw+ce*np.stack((np.cos(tilt),np.sin(tilt)),axis=-1)
    c=k.rotate(cw,np.rad2deg(-pitch))
    e=k.rotate(end,np.rad2deg(-pitch))
    p=c+d.row[4]*(e-c)
    side=k.constants(d.row[:10])[3]
    dd,exist=intersect_from_origin(p,od,pd,side)
    gamma=np.deg2rad(np.stack((k.azimuth(c),k.azimuth(dd)),axis=-1))
    return gamma,good&exist


def equalize_roll(d,q,pitch):
    def imbalance(roll):
        xyz,n,hips,w,a,reg=m.positions(d,q,pitch,roll)
        v=np.column_stack((xyz[:,3,2]-.05,w[:,2],a[:,2])).min(axis=1)
        return v[1]-v[0]
    angle=np.deg2rad(12.)
    if abs(imbalance(0.))<1e-10:
        return 0.
    lo,hi=imbalance(-angle),imbalance(angle)
    if lo*hi>=0:
        return -angle if abs(lo)<abs(hi) else angle
    return brentq(imbalance,-angle,angle,xtol=1e-11)


def parameters():
    # Pitch and CPE motion are independent. Relative phase may lead or lag.
    limits=np.array([[-.38,.38],[-.20,.20],[-.16,.16],[-.16,.16],
                     [-.065,.065],[-.065,.065],[-.065,.065],[-.065,.065],
                     [-.20,.20],[-.20,.20]])
    seq=qmc.Sobol(len(limits),scramble=True,seed=521).random_base2(8)
    return np.vstack((np.zeros(len(limits)),qmc.scale(seq,limits[:,0],limits[:,1])))


def path(d,mass,p,samples=61):
    start,_=standing(d,mass)
    pitch_end=np.deg2rad(d.row[9])
    initial=flat_controls(d,start[0,:,0],0.)
    endpoint=flat_controls(d,np.deg2rad(d.row[13:15]),pitch_end)
    t=np.linspace(0.,1.,samples)
    evt=4*t*(1-t)
    stagger=p[0]*evt
    lam=np.clip(np.column_stack((t+stagger,t-stagger)),0.,1.)
    tau=lam*lam*(3-2*lam)
    main=t*t*(3-2*t)
    controls=initial+tau[...,None]*(endpoint-initial)
    controls[...,0]+=evt[:,None]*np.array(p[4:6])
    controls[...,1]+=evt[:,None]*np.array(p[6:8])
    pitch=pitch_end*main+p[1]*evt
    gam,okay=solve_flat(d,controls,pitch[:,None])
    if not okay.all():
        return None
    tilt=evt[:,None]*np.array(p[2:4])
    q=m.orientations(gam,tilt)
    poses=[]
    for i in range(len(t)):
        roll=equalize_roll(d,q[i],pitch[i])
        h,_,reg=m.gaps_for(d,q[i],pitch[i],roll)
        dq,_=m.spherical(q[i],d)
        if not reg.all() or not (.38<=h<=.90) or not np.isfinite(dq).all():
            return None
        if abs(np.rad2deg(q[i,...,1])-90).max()>d.theta_limit or abs(np.rad2deg(dq)).max()>d.phi_limit+1e-6:
            return None
        if m.kinematic_clearance(d,q[i])<0:
            return None
        poses.append((q[i],pitch[i],roll))
    return poses


def geometric_snapshot(d,q,pitch,roll,mass):
    xyz,n,hip,w,a,_=m.positions(d,q,pitch,roll)
    h,gap,_=m.gaps_for(d,q,pitch,roll)
    com,*_=m.mass_state(d,xyz,hip,pitch,roll,mass)
    measured=np.stack((xyz[:,3],w,a),axis=1)
    ids=np.argwhere(gap<=m.GAP_TOL)
    points=[]
    for leg,kind in ids:
        if kind==0 and d.ankle_limit>0:
            points.extend(measured[leg,kind,:2]+[l,dv] for l in (-d.foot_half,d.foot_half) for dv in (-.05,.05))
        else:
            points.append(measured[leg,kind,:2])
    margin=m.geometric_margin(points,com[:2])
    if len(ids)==2 and (ids[:,1]==0).all():
        fixed_feet=measured[:,0,:2]
        foot_span=np.linalg.norm(fixed_feet[1]-fixed_feet[0])
    else:
        foot_span=np.nan
    return margin,foot_span,float(h)


def rank_geometric(d,mass,poses):
    a=np.array([geometric_snapshot(d,*x,mass) for x in poses])
    # Sticking of two already planted feet imposes a constant separation.
    consecutive=np.isfinite(a[1:,1])&np.isfinite(a[:-1,1])
    foot_change=np.abs(np.diff(a[:,1]))[consecutive]
    slip=np.sum(foot_change) if len(foot_change) else 0.
    margin=a[:,0].min()
    return float(margin-.30*slip),float(margin),float(slip)


def optimize(d,mass,seq):
    ranked=[]
    for p in seq:
        poses=path(d,mass,p,21)
        if poses is None:
            continue
        score,margin,slip=rank_geometric(d,mass,poses)
        ranked.append((score,margin,slip,p))
    ranked.sort(key=lambda x:x[0],reverse=True)
    for score,margin,slip,p in ranked:
        poses=path(d,mass,p,161)
        if poses is not None:
            return poses,dict(scanned=len(seq),geometric_trials=len(ranked),
                 score=score,first_grid_margin=margin,seed_foot_span_motion=slip,
                 parameters=p.tolist())
    return None,dict(scanned=len(seq),geometric_trials=len(ranked))


def evaluate(d,mass,poses):
    states=[]
    offsets=np.zeros(2); prev=None; both_slip=0.
    for q,pitch,roll in poses:
        ev=m.contact_model(d,q,pitch,roll,mass)
        feet=ev['xyz'][:,3,:2]
        current=np.array(ev['gaps'][:,0]<=m.GAP_TOL)
        if prev is not None:
            fixed=prev[0]&current
            if fixed.any():
                diff=prev[1][fixed]-feet[fixed]
                new=diff.mean(axis=0)
                if fixed.sum()>1:
                    both_slip+=np.linalg.norm(diff[0]-diff[1])
                offsets+=new
        prev=(current,feet)
        ev['body_xy']=offsets.copy()
        states.append(ev)
    tq=np.stack([z['torque'] for z in states])
    finite=np.isfinite(tq).all(axis=1)
    t=np.linspace(0,SECONDS,len(states))
    rpm=np.gradient(np.stack([z['dq'] for z in states]),t,axis=0,edge_order=2)/6.
    amplitudes=np.max(abs(tq[finite]),axis=1) if finite.any() else np.array([])
    above=np.zeros(len(poses),dtype=bool)
    above[finite]=amplitudes>m.RATED
    longest=max((len(list(x)) for y,x in groupby(above) if y),default=0)
    dt=SECONDS/(len(poses)-1)
    contacts=np.array([z['gaps']<=m.GAP_TOL for z in states])
    order=np.flatnonzero(np.r_[True,np.any(contacts[1:]!=contacts[:-1],axis=(1,2))])
    summary=dict(mass_kg=mass,balanced_samples=int(finite.sum()),samples=len(states),
                 min_support_margin_mm=1000*min(z['margin'] for z in states),
                 start_torque_Nm=float(abs(tq[0]).max()) if finite[0] else None,
                 end_torque_Nm=float(abs(tq[-1]).max()) if finite[-1] else None,
                 peak_on_balanced_frames_Nm=float(amplitudes.max()) if finite.any() else None,
                 above_continuous_duration_s=float(above.sum()*dt),longest_over_continuous_s=float(longest*dt),
                 torque_rms_partial_Nm=np.sqrt(np.mean(tq[finite]**2,axis=0)).tolist() if finite.any() else None,
                 peak_actuator_rpm=float(abs(rpm).max()),peak_rotor_rpm=float(abs(rpm).max()*15),
                 double_foot_span_motion_mm=float(1000*both_slip),
                 min_clearance_mm=1000*min(z['clearance'] for z in states),
                 fixed_mass_kg=states[0]['fixed_mass'],chassis_kg=states[0]['chassis_mass'],
                 min_height_mm=1000*min(z['height'] for z in states),
                 sequence=[dict(seconds=float(t[i]),touch=['LR'[l]+'EWA'[p] for l,p in np.argwhere(contacts[i])],
                                O_mm=1000*states[i]['height'],pitch_deg=float(np.rad2deg(states[i]['pitch'])),
                                roll_deg=float(np.rad2deg(states[i]['roll']))) for i in order])
    return states,rpm,summary


def deployment(d,mass,poses,states):
    records=[]
    for i,((q,pitch,roll),ev) in enumerate(zip(poses,states)):
        if ev['success'] and max(abs(ev['torque']))<=m.LIMIT:
            continue
        candidates=[l for l in range(2) if 1e-5<ev['gaps'][l,2]<.9]
        choices=[]
        for count in range(1,len(candidates)+1):
            for active in combinations(candidates,count):
                extension=np.zeros(2)
                extension[list(active)]=ev['gaps'][list(active),2]
                trial=m.contact_model(d,q,pitch,roll,mass,deploy=extension)
                if trial['success'] and np.max(abs(trial['torque']))<=m.LIMIT:
                    choices.append((list(active),extension.tolist(),float(np.max(abs(trial['torque'])))))
        if choices:
            active,stroke,peak=min(choices,key=lambda x:max(x[1]))
            records.append(dict(frame=i,active=active,stroke_mm=(1000*np.array(stroke)).tolist(),
                                height_mm=1000*ev['height'],peak_torque_Nm=peak))
        else:
            records.append(dict(frame=i,active=[],stroke_mm=None,height_mm=1000*ev['height'],peak_torque_Nm=None))
    return records


def main():
    m.OUT.mkdir(exist_ok=True,parents=True)
    seq=parameters()
    all_data={}
    for name,d in read_designs().items():
        _,x=standing(d,MASS)
        base,info=optimize(d,MASS,seq)
        if base is None:
            all_data[name]=dict(search=info,standing_E_x_mm=x)
            print(name,'no geometric path',info,flush=True)
            continue
        st,rpm,result=evaluate(d,MASS,base)
        alternatives={}
        for label,design,bodymass in [('12',d,12),('18',d,18),('20',d,20),('central',replace(d,central=True),15),
                     ('light_wheel',replace(d,wheel_mass=.7),15),('heavy_wheel',replace(d,wheel_mass=1.5),15),
                     ('finite_ankle',replace(d,ankle_limit=5.),15)]:
            # Centre the feet for the new mass before solving a continuation.
            prm=np.array(info['parameters'])
            p=path(design,bodymass,prm,81)
            if p is not None:
                _,_,alternatives[label]=evaluate(design,bodymass,p)
        files=m.OUT
        np.savez_compressed(files/f'{name}_best_trial.npz',q=np.array([x[0] for x in base]),
             posture=np.asarray([[x[1],x[2]] for x in base]),rpm=rpm,
             **{n:np.asarray([x[n] for x in st]) for n in ('height','gaps','xyz','com','force','torque',
                                                          'friction_margin','margin','body_xy','dq','hips')})
        all_data[name]=dict(search=info,standing_E_x_mm=x,snapshot=result,alternate=alternatives,
                            deployment=deployment(d,MASS,base,st))
        print(name,info['geometric_trials'],result['balanced_samples'],
              round(result['min_support_margin_mm'],1),result['end_torque_Nm'],flush=True)
    (m.OUT/'第三轮_双腿路径与力平衡.json').write_text(json.dumps(all_data,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
