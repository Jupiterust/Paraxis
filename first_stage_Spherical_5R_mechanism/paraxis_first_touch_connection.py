"""Attempt to connect a sticking-foot approach to a zero-load main-wheel touch."""

import json

import numpy as np
from scipy.optimize import brentq

import paraxis_contact_paths as p
import paraxis_contact_model as m
import paraxis_planted_paths as plant
from support_footwheel_b2 import first_contact_states
from paraxis_contact_events import left_on_event


def assess(d):
    branches=list(first_contact_states(d.row,'W',np.arange(395.,641.,5.),np.arange(-22.,25.,2.),d.phi_limit))
    if not branches:
        return dict(candidates=0,witness_count=0)
    grid=np.concatenate(branches)
    prospects=[]
    for e in grid:
        for roll in np.deg2rad([-10.,-5.,0.,5.,10.]):
            z=left_on_event(d,e[7:9],'W',np.deg2rad(e[1]),roll)
            if z is None:
                continue
            q,h,pitch,pos=z
            def pad(s):
                q,xyz,com,gap,ok=plant.stance_at(d,15.,h,pos-s/2,s,pitch,roll)
                feet=xyz[:,3,:2]
                return np.cross(np.r_[feet[1]-feet[0],0.],np.r_[com[:2]-feet[0],0.])[2],q,gap,ok
            for lo,hi in ((-.45,0.),(0.,.45)):
                a=pad(lo); b=pad(hi)
                if a[0]*b[0]>0:
                    continue
                spread=brentq(lambda s:pad(s)[0],lo,hi,xtol=1e-11)
                _,angles,gap,ok=pad(spread)
                if max(abs(angles[0]-q[0]).ravel())>1e-5 or not ok or min(gap)<-1e-6:
                    continue
                ev=m.contact_model(d,angles,pitch,roll,15.)
                if ev is None or not ev['angle_ok'] or not ev['success']:
                    continue
                peak=max(abs(ev['torque']))
                prospects.append((abs(spread),float(peak),h,spread,pitch,roll,ev['force'][0,1,2]))
    ranked=sorted(prospects)
    connected=[]
    for sp,tq,h,spread,pitch,roll,force in ranked[:35]:
        scale=(.8-h)/.4
        if scale<=0:
            continue
        path=plant.prefix(d,15.,spread,pitch/scale,roll/scale,steps=121,export=True)
        if not path or path['why']!='first_contact':
            continue
        snapshot=path['summary']
        if (snapshot['balanced_samples']!=snapshot['samples'] or
                (snapshot['peak_on_balanced_frames_Nm'] or np.inf)>m.LIMIT or
                abs(path['data'][-1]['h']-h)>.004):
            continue
        connected.append(dict(foot_separation_mm=1000*sp,arrival_h_mm=1000*h,
                              angle_torque_Nm=tq,wheel_touch_N=force,trace=path))
    return dict(candidates=len(grid),witness_count=len(prospects),
                min_foot_separation_mm=1000*min((z[0] for z in ranked),default=0.) if ranked else None,
                min_peak_torque_Nm=min((z[1] for z in ranked),default=None),
                connected=connected[:3])


def main():
    output={}
    for name in ('N0524','N0372','B3','N0049'):
        case=assess(p.read_designs()[name])
        output[name]=case
        print(name,case.get('witness_count'),len(case.get('connected',[])),flush=True)
    (m.OUT/'第三轮_零载首触与固定足底连接.json').write_text(json.dumps(output,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
