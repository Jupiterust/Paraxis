"""Contact-manifold searches for both sides of the known N0372 handover."""

from itertools import product
import json

import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc

import paraxis_staged_foot as s
import paraxis_contact_paths as p
import paraxis_wheel_compliance as w
from support_footwheel_b2 import first_contact_states
from screen_planar_stance import intersect_from_origin
import search_footwheel as k


d=s.f.designs()['N0372']
specs, springs=w.profiles()


def config(h):
    a,b=springs[h]
    return s.Elastic(a,b/a,1.,0.),(.09,.09) if h==397 else (.15,.03),-.025 if h==397 else -.055


def at_feet(height,x,pitch,spread):
    q,_,ok,_,_=s.f.batch_poses(d,np.asarray(height),np.asarray(x),np.asarray(pitch),np.asarray(spread))
    return q if ok else None


def valid(q,pitch):
    if q is None:
        return False
    dq,_=s.m.spherical(q,d)
    return np.isfinite(dq).all() and abs(np.rad2deg(dq)).max()<=d.phi_limit+1e-7 and +        abs(np.rad2deg(q[:,:,1])-90).max()<=5.+1e-7 and s.m.kinematic_clearance(d,q)>=0.


def evaluate(q,h,pitch,elastic,sole,cx,modes,roll=0.,**kwargs):
    if not valid(q,pitch):
        return None
    st=s.prepare(d,q,pitch,roll)
    return s.statics(st,h,elastic,sole,cx,modes,**kwargs)


def pose_wheel(x,tilt,h,pitch,caster=False):
    ce=d.lengths[2]
    if caster:
        a,b=d.caster_offset
        z=d.aux_radius-h-a*np.sin(tilt)-b*np.cos(tilt)
    else:
        z=d.radius-h-d.wheel_ratio*ce*np.sin(tilt)
    gam,ok=p.solve_flat(d,np.array([z,tilt]),pitch)
    return s.m.orientations(gam) if ok else None


def landing_rows():
    bounds=np.arange(385.,481.,5.)
    pi=np.arange(-24.,25.,2.)
    both=list(first_contact_states(d.row,'WA',bounds,pi,d.phi_limit))
    return np.concatenate(both) if both else np.empty((0,9))


def wheel_at(focus,h,pitch,tilt,right_x):
    lx=pose_wheel(0,tilt,h,pitch)
    sp=at_feet(h,right_x,pitch,0)
    if lx is None or sp is None:
        return None
    return np.stack((lx,sp[1]))


def first_pose(h):
    z=specs[h]
    return at_feet(z[2],z[3],z[4],z[1]), z[2], z[4],z[3]-z[1]/2


def score(row):
    return float(max(abs(row['motors']))+1.5*row['friction']+120*max(0.,.008-(row['cop_margin'] or 0.)))


def unload_witness(h):
    e,sole,cx=config(h)
    q,z,pitch,x=first_pose(h)
    old=s.prepare(d,q,pitch)
    a=s.statics(old,z,e,sole,cx,('EW','E'),normal={(0,1):29.43})
    wmax=s.statics(old,z,e,sole,cx,('EW','E'),optimize=(0,1,1))
    emin=s.statics(old,z,e,sole,cx,('EW','E'),optimize=(0,0,-1))
    out=dict(original_W_max_N=float(wmax['forces'][0,1,2]) if wmax else None,
             original_E_min_N=float(emin['forces'][0,0,2]) if emin else None,
             original_E_at_29N=float(a['forces'][0,0,2]) if a else None)
    start=old['angle'][0]
    trial=[]
    # The E/W geometry locks the left world CPE angle while both are in contact.
    for hh,pp,rx in product(np.linspace(.385,.48,20),np.deg2rad(np.arange(-24,25,3)),np.arange(-.5,.301,.025)):
        if abs(hh-z)>.13:
            continue
        q1=wheel_at(0,hh,pp,start,rx)
        if not valid(q1,pp):
            continue
        st=s.prepare(d,q1,pp)
        g=s.statics(st,hh,e,sole,cx,('EW','E'),optimize=(0,0,-1))
        if g is None:
            continue
        v=g['forces'][0,0,2]
        trial.append((v,score(g),hh,pp,rx,q1,g))
    trial.sort(key=lambda x:x[:5])
    out['grid_feasible']=len(trial)
    out['grid_best']=[dict(E_min_N=float(v),W_N=float(g['forces'][0,1,2]),height_mm=hh*1000,
                           pitch_deg=np.rad2deg(pp),right_E_mm=rx*1000,
                           left_stance_deg=np.rad2deg(s.prepare(d,q1,pp)['angle'][0]))
                      for v,_,hh,pp,rx,q1,g in trial[:5]]
    return out,trial


def swing_sweep(fixed_height=.8,theta_limit=5.,count=12):
    """Single-foot onset check around the documented aligned 800 mm stance."""
    q,_=p.standing(d,15)
    elastic,sole,cx=config(450)
    st=s.prepare(d,q)
    xc=st['xyz'][1,3,0]
    u=qmc.Sobol(6,scramble=True,seed=229).random_base2(count)
    params=qmc.scale(u,[-.20,-.16,-.22,-.16,-.18,-.14],[.20,.16,.22,.16,.18,.14])
    records=[]
    for roll,base_pitch,yaw_r,tilt_l,dx_1,dx_2 in params:
        h=fixed_height
        hip=(np.array([0.,.2,0.])@s.Rotation.from_euler('xy',[roll,-base_pitch]).as_matrix().T)
        rot=s.Rotation.from_euler('xy',[roll,-base_pitch]).as_matrix()
        basis=s.Rotation.from_euler('z',yaw_r).as_matrix()
        goal=np.array([xc+dx_1,.05-h])-hip[[0,2]]
        rv=np.linalg.solve(basis[np.ix_([0,2],[0,2])],goal)
        right,ok=k.inverse(d.row[:10],rv*1000)
        if not ok:
            continue
        rg=np.array([k.azimuth(right[0]),k.azimuth(right[1])])
        lq=q[0,:,0]+[dx_2,-dx_2]
        shape=np.deg2rad(rg)
        rv=np.column_stack((np.sin(shape),np.zeros(2),-np.cos(shape)))@basis.T@rot
        pitch_r=np.arctan2(rv[:,0],-rv[:,2])
        theta_r=np.arccos(np.clip(rv[:,1],-1,1))
        pose=np.stack((s.m.orientations(lq,tilt_l),np.stack((pitch_r,theta_r),axis=1)))
        dq,_=s.m.spherical(pose,d)
        if not np.isfinite(dq).all() or abs(np.rad2deg(dq)).max()>d.phi_limit or +                abs(np.rad2deg(pose[:,:,1])-90).max()>theta_limit or s.m.kinematic_clearance(d,pose)<0:
            continue
        z=s.prepare(d,pose,base_pitch,roll)
        com=z['com']
        lateral=abs(z['xyz'][1,3,1]-com[1])-.05
        records.append((lateral,pose,base_pitch,roll))
    records.sort(key=lambda a:a[0])
    count=0
    for lateral,pose,pitch,roll in records[:65]:
        r=s.statics(s.prepare(d,pose,pitch,roll),fixed_height,elastic,sole,cx,
                    ('F','E'),air_model='horizontal')
        count+=int(bool(r))
    return dict(height_mm=1000*fixed_height,theta_window_deg=theta_limit,sampled=len(params),
                angle_clearance_pass=len(records),static_single_foot=count,
                min_lateral_com_gap_mm=1000*records[0][0] if records else None)


if __name__=='__main__':
    s.OUT.mkdir(exist_ok=True,parents=True)
    result={'prep':[swing_sweep(),swing_sweep(.7,count=11),swing_sweep(.6,count=11),
                    swing_sweep(.8,12.,11)]}
    print('prep',result['prep'],flush=True)
    for h in (397,450):
        result[h],_=unload_witness(h)
        print(h,result[h],flush=True)
    (s.OUT/'错步准备与卸载筛选.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
