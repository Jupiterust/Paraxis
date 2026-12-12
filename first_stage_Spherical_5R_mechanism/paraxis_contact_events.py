"""Explicit mixed contact event screen with gravity, non-negative reactions and real reach."""

import json
from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import paraxis_contact_model as m
import paraxis_contact_paths as p
import search_footwheel as k
from support_footwheel_b2 import first_contact_states


def left_on_event(d,angles,kind,pitch,roll):
    qs=m.orientations(np.deg2rad(np.tile(angles,(2,1))))
    first,second={'W':(0,1),'A':(0,2),'WA':(1,2)}[kind]
    def relative(value):
        _,gaps,_=m.gaps_for(d,qs,value,roll)
        return gaps[0,first]-gaps[0,second]
    if abs(relative(pitch))>1e-10:
        if relative(pitch-.11)*relative(pitch+.11)>0:
            return None
        pitch=brentq(relative,pitch-.11,pitch+.11,xtol=1e-12)
    xyz,n,hip,w,a,reg=m.positions(d,qs,pitch,roll)
    z=np.column_stack((xyz[:,3,2]-.05,w[:,2],a[:,2]))
    if abs(pitch)>np.deg2rad(25) or not reg.all() or z[0].min()<z[0,first]-1e-8:
        return None
    return qs,float(-z[0,first]),pitch,xyz[0,3,0]


def screen(d,mass,mode):
    samples=np.concatenate(list(first_contact_states(d.row,mode,np.arange(390.,621.,8.),
                         np.arange(-20.,24.01,2.),d.phi_limit))) if mode!='A' else None
    if samples is None:
        blocks=list(first_contact_states(d.row,mode,np.arange(390.,701.,5.),np.arange(-25.,25.1,1.),d.phi_limit))
        samples=np.concatenate(blocks) if blocks else np.empty((0,9))
    if not len(samples):
        return dict(planar_event_samples=0)
    shortlist=[]
    geom_count=0
    for event in samples[::max(1,len(samples)//110)]:
        for roll in np.deg2rad([-8.,0.,8.]):
            left=left_on_event(d,event[7:9],mode,np.deg2rad(event[1]),roll)
            if left is None:
                continue
            a,h,pitch,ex=left
            for diff in np.arange(-.40,.401,.025):
                spread=diff
                rot=m.Rotation.from_euler('xy',[roll,-pitch]).as_matrix()
                hip=np.array([0.,m.TRACK/2,0.])@rot.T
                rel=np.array([ex-spread,.05-h])-hip[[0,2]]
                e=np.linalg.solve(rot[np.ix_([0,2],[0,2])],rel)
                points,ok=k.inverse(d.row[:10],e*1000)
                if not ok:
                    continue
                rq=m.orientations(np.deg2rad([k.azimuth(points[0]),k.azimuth(points[1])]))
                q=np.stack((a[0],rq))
                hh,gaps,reg=m.gaps_for(d,q,pitch,roll)
                if abs(hh-h)>1e-7 or not reg.all():
                    continue
                angle,_=m.spherical(q,d)
                if abs(np.rad2deg(angle)).max()>d.phi_limit or m.kinematic_clearance(d,q)<0:
                    continue
                geom_count+=1
                qinfo=(q,pitch,roll)
                penalty=abs(diff)*.05
                margin=0.
                if mode!='WA' and d.ankle_limit==0.:
                    # The other foot is an effective point and the fixed
                    # ankle stage needs enough force at the new contact.
                    penalty += abs(h-.48)*.05
                margin,_,_=p.geometric_snapshot(d,*qinfo,mass)
                shortlist.append((margin-penalty,margin,h,spread,qinfo))
    shortlist.sort(key=lambda x:x[0],reverse=True)
    best=[]
    for _,margin,h,spread,config in shortlist[:60]:
        ev=m.contact_model(d,*config,mass)
        if not ev or not ev['success']:
            continue
        peak=float(abs(ev['torque']).max())
        force=ev['force']
        if mode=='WA':
            new_contact=force[0,2,2]
        else:
            new_contact=force[0,'EWA'.index(mode),2]
        if new_contact<1e-3:
            continue
        best.append(dict(peak_Nm=peak,geometric_margin_mm=1000*margin,height_mm=1000*h,
                         feet_separation_mm=1000*spread,angle_deg=ev['dq'].tolist(),
                         pitch_deg=float(np.rad2deg(config[1])),roll_deg=float(np.rad2deg(config[2])),
                         new_contact_N=float(new_contact),force_N=np.nan_to_num(force,nan=0.).tolist(),
                         q_rad=config[0].tolist(),
                         actual_contacts=['LR'[l]+'EWA'[i] for l,i in np.argwhere(ev['gaps']<=m.GAP_TOL)],
                         torque_Nm=ev['torque'].tolist()))
    best.sort(key=lambda x:x['peak_Nm'])
    return dict(planar_event_samples=len(samples),paired_geometry=geom_count,
                lp_checked=min(60,len(shortlist)),force_balanced=len(best),
                under_peak=sum(x['peak_Nm']<=m.LIMIT for x in best),
                only_left_main_wheel=sum('LW' in x['actual_contacts'] and 'RW' not in x['actual_contacts']
                                         for x in best),
                max_effective_margin_mm=1000*max((x[1] for x in shortlist),default=-1.),
                witnesses=best[:3])


def overlap(d,mass):
    h=np.arange(390.,540.1,4.)
    pi=np.arange(-18.,23.,2.)
    events={}
    for kind in ('W','WA'):
        parts=list(first_contact_states(d.row,kind,h,pi,d.phi_limit))
        events[kind]=np.concatenate(parts) if parts else np.empty((0,9))
    bins={}
    for x in events['W']:
        bins.setdefault(tuple(x[:2]),[]).append(x)
    result=[]
    pairs=0
    for left in events['WA']:
        for right in bins.get(tuple(left[:2]),[]):
            pairs+=1
            q=m.orientations(np.deg2rad(np.array([left[7:9],right[7:9]])))
            pitch=np.deg2rad(left[1])
            if m.kinematic_clearance(d,q)<0:
                continue
            snapshot=m.contact_model(d,q,pitch,0,mass)
            if snapshot and snapshot['success'] and snapshot['angle_ok']:
                result.append(dict(peak_Nm=float(abs(snapshot['torque']).max()),
                                   margin_mm=1000*snapshot['margin'],
                                   main_L_N=float(snapshot['force'][0,1,2]),
                                   aux_L_N=float(snapshot['force'][0,2,2]),
                                   main_R_N=float(snapshot['force'][1,1,2]),
                                   h_mm=1000*snapshot['height'],pitch_rad=pitch,q_rad=q.tolist()))
    result.sort(key=lambda x:x['peak_Nm'])
    return dict(paired_geometry=pairs,force_balanced=len(result),
                loaded_aux_under_peak=sum(x['peak_Nm']<=m.LIMIT and x['aux_L_N']>=1 for x in result),
                witnesses=result[:3])


def main():
    d=p.read_designs()
    out={}
    for name in ('N0524','N0372','B3','N0049'):
        out[name]={}
        for mode in ('W','A','WA'):
            try:
                out[name][mode]=screen(d[name],15.,mode)
            except ValueError as error:
                if 'need at least one array' not in str(error):
                    raise
                out[name][mode]=dict(planar_event_samples=0)
            print(name,mode,{k:v for k,v in out[name][mode].items() if k!='witnesses'},flush=True)
        out[name]['WA_WE']=overlap(d[name],15.)
    (m.OUT/'第三轮_混合接触节点.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
