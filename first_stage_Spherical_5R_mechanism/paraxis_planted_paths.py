"""Search sticking-foot prefixes up to the first new wheel or caster contact."""

import json
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc

import paraxis_contact_model as m
import paraxis_contact_paths as p
import search_footwheel as k


def stance_at(d,mass,h,shift,spread,pitch,roll):
    rot=m.Rotation.from_euler('xy',[roll,-pitch]).as_matrix()
    hips=np.array([[0,-m.TRACK/2,0],[0,m.TRACK/2,0.]])@rot.T
    desired=np.column_stack((np.array([spread/2,-spread/2])+shift,np.full(2,.05-h)))
    world_xz=desired-hips[:,[0,2]]
    body_foot=world_xz@np.linalg.inv(rot[np.ix_([0,2],[0,2])]).T
    row=np.broadcast_to(d.row[:10],(2,10))
    poses,ok=k.inverse(row,body_foot*1000)
    gamma=np.stack([k.azimuth(pose) for pose in poses[:2]],axis=1)
    q=m.orientations(np.deg2rad(gamma))
    xyz,n,hip,w,a,regular=m.positions(d,q,pitch,roll)
    stats,_,_=m.mass_state(d,xyz,hip,pitch,roll,mass)
    return q, xyz, stats, np.r_[w[:,2]+h,a[:,2]+h], bool(ok.all() and regular.all())


def balance_feet(d,mass,h,spread,pitch,roll):
    shift=0.
    pose=None
    for _ in range(24):
        pose=stance_at(d,mass,h,shift,spread,pitch,roll)
        _,position,com,_,reg=pose
        if not reg:
            return None
        x=position[:,3,:2]
        factor=(com[1]-x[0,1])/(x[1,1]-x[0,1])
        if not 0<=factor<=1:
            return None
        remaining=com[0]-((1-factor)*x[0,0]+factor*x[1,0])
        if abs(remaining)<=5e-12:
            return pose
        shift+=remaining
    return None


def prefix(d,mass,spread,max_pitch,max_roll,steps=31,export=False):
    def parameters(h):
        t=(.8-h)/.4
        return max_pitch*t, max_roll*t
    trace=[]
    first=None; reason='height_bound'
    prev_height=.8
    for h in np.linspace(.8,.40,steps):
        pitch,roll=parameters(h)
        pose=balance_feet(d,mass,h,spread,pitch,roll)
        if pose is None:
            reason='closed_loop'
            break
        q,xyz,com,gaps,okay=pose
        dq,_=m.spherical(q,d)
        if abs(np.rad2deg(dq)).max()>d.phi_limit+1e-5:
            reason='angle_window'
            break
        if min(gaps)<=0.:
            def f(hh):
                theta,rho=parameters(hh)
                r=balance_feet(d,mass,hh,spread,theta,rho)
                return min(r[3]) if r else -.001
            endpoint=brentq(f,h,prev_height,xtol=1e-10)
            pp,rr=parameters(endpoint)
            state=balance_feet(d,mass,endpoint,spread,pp,rr)
            first=np.flatnonzero(abs(state[3])<=1e-7).tolist()
            trace.append((state[0],pp,rr,endpoint))
            reason='first_contact'
            break
        trace.append((q,pitch,roll,h))
        prev_height=h
    if export:
        if not trace:
            return {}
        st,rpm,s=p.evaluate(d,mass,[x[:3] for x in trace])
        return dict(summary=s,first=first,why=reason,data=[dict(q=x[0].tolist(),pitch=x[1],roll=x[2],h=x[3]) for x in trace])
    last=trace[-1][3] if trace else .8
    return last,first,reason


def main():
    pts=qmc.Sobol(3,scramble=True,seed=702).random_base2(7)
    values=qmc.scale(pts,[0.,-.30,-.14],[.30,.30,.14])
    values=np.vstack(([0.,0.,0.],values))
    out={}
    for name, d in p.read_designs().items():
        pool=[]
        for i,x in enumerate(values):
            h,first,why=prefix(d,15.,*x)
            pool.append((h,not bool(first),i,why))
        chosen={ix for _,_,ix,why in sorted(pool)[:5]}
        for _,_,ix,why in pool:
            if why=='first_contact':
                chosen.add(ix)
        subset=[]
        for i in sorted(chosen):
            case=prefix(d,15.,*values[i],steps=121,export=True)
            if case:
                case['parameters']=values[i].tolist()
                subset.append(case)
        out[name]=dict(trials=len(values),first_contact_found=len([x for x in pool if x[-1]=='first_contact']),
                       deepest_sample_height_mm=1000*min(x[0] for x in pool),paths=subset)
        print(name,out[name]['first_contact_found'],round(out[name]['deepest_sample_height_mm'],1),flush=True)
    (m.OUT/'第三轮_双脚固定前段.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
