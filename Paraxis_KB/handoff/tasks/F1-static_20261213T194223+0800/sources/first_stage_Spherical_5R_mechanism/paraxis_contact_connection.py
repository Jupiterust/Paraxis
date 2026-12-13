"""Search for staged load transfer through exact E/W/A contact equalities."""

from dataclasses import asdict, replace
from itertools import product
import json

import numpy as np

import paraxis_staged_paths as p
import paraxis_staged_foot as s
import paraxis_wheel_compliance as w


def oc(st):
    return s.reference(st,s.Elastic(1.,0.,0.,1.))[0]


def flat_terminal():
    return w.terminal_state(p.d,None)[1]


def summarize(rows):
    cp=[x[3]['cop_margin'] for x in rows if x[3]['cop_margin'] is not None]
    return dict(samples=len(rows),max_motor_Nm=float(max(abs(x[3]['motors']).max() for x in rows)),
                peak_friction=float(max(x[3]['friction'] for x in rows)),
                min_CoP_mm=float(1000*min(cp)) if cp else None,
                min_foot_gap_mm=float(1000*min(x[3]['foot_gap'].min() for x in rows)))


def point(q,h,pi,e,sole,cx,modes,**kw):
    v=p.evaluate(q,h,pi,e,sole,cx,modes,**kw)
    return (q,h,pi,v,modes) if v else None


def unload_gate(h):
    e,sole,cx=p.config(h)
    q,z,pitch,rx=p.first_pose(h)
    start=s.prepare(p.d,q,pitch)
    tilt=start['angle'][0]
    at=oc(start)[0]
    neutral=s.FOOT_MASS*s.m.G*cx/e.stiffness
    shift=neutral-tilt-e.rest
    best=[]
    found=[]
    def fixed_spacing(height):
        wpart=lambda hh:p.d.radius-hh-p.d.wheel_ratio*p.d.lengths[2]*np.sin(tilt)
        oc_len=p.d.lengths[0]
        return rx+np.sqrt(oc_len**2-wpart(z)**2)-np.sqrt(oc_len**2-wpart(height)**2)
    for dz,dp,delay in product(np.arange(-.06,.105,.005),np.deg2rad(np.arange(-16.,18.,2.)),
                                  [0.,.175,.35]):
        hh=z+dz
        pp=pitch+dp
        x=fixed_spacing(hh)
        dx=x-rx
        if not .36<hh<.52:
            continue
        a=p.wheel_at(0,hh,pp,tilt,x)
        if not p.valid(a,pp):
            continue
        st=s.prepare(p.d,a,pp)
        target=oc(st)[0]
        swing=target-at
        if abs(swing)<.045:
            continue
        e1=replace(e,schedule_gain=shift,schedule_start=at-pitch+delay*(swing-dp),
                   schedule_width=(1-delay)*(swing-dp),schedule_source='OC',trigger_world=False)
        if abs(e1.schedule_width)<.04:
            continue
        if abs(s.reference(start,e1)[0][1]-s.reference(start,e)[0][1])>1e-9:
            continue
        end=point(a,hh,pp,e1,sole,cx,('EW','E'),normal={(0,0):0.},aux={(0,1):29.43})
        if end is None:
            continue
        found.append((abs(dz)+.2*abs(dx)+.04*abs(dp),dz,dx,dp,delay,e1,end))
    found.sort(key=lambda v:v[0])
    for _,dz,dx,dp,delay,e1,_ in found[:110]:
        rows=[]
        for ti in np.linspace(0.,1.,71):
            h2=z+ti*dz
            p2=pitch+ti*dp
            x2=fixed_spacing(h2)
            a=p.wheel_at(0,h2,p2,tilt,x2)
            norms = {(0,0):0.} if ti>=1.-1e-10 else None
            if ti==0.:
                norms={(0,1):29.43}
            b=point(a,h2,p2,e1,sole,cx,('EW','E'),normal=norms,aux={(0,1):29.43})
            if not b:
                break
            rows.append(b)
        if len(rows)==71:
            best.append((summarize(rows)['max_motor_Nm'],rows,e1))
            if len(best)==6:
                break
    described=dict(endpoint_candidates=len(found),connected=len(best))
    if best:
        _,row,el=min(best,key=lambda a:a[0])
        return described,row,el
    return described,None,None


def staged_reaction(h):
    """Event sample of the constraint reaction, with foot local centre of mass."""
    elastic,sole,x=p.config(h)
    end=flat_terminal()
    st=s.prepare(p.d,end['q'],end['pitch'])
    stow=[]
    for target in (.02,.039):
        for hh in np.arange(.42,.486,.001):
            for mode in ('free','horizontal','limit','cam','oc_cam'):
                angles=s.airborne(st,hh,elastic,sole,x,mode,clear=target if mode in ('limit','cam','oc_cam') else 0.)
                if angles is None:
                    continue
                a,forces,_,curv,gap=angles
                stow.append(dict(ground_height_O_mm=1000*hh,desired_mm=1000*target,mode=mode,
                             relative_L_deg=np.rad2deg(st['angle'][0]-a[0]),
                             world_L_deg=np.rad2deg(a[0]),clear_L_mm=1000*gap[0],
                             stop_Nm=forces[0],curvature=curv[0]))
    return stow


def serialize(rows):
    result=[]
    for i,(q,h,pitch,x,modes) in enumerate(rows):
        result.append(dict(i=i,O_mm=1000*h,pitch_deg=np.rad2deg(pitch),mode_L=modes[0],mode_R=modes[1],
                           L_foot_N=x['forces'][0,0,2],R_foot_N=x['forces'][1,0,2],
                           L_wheel_N=x['forces'][0,1,2],R_wheel_N=x['forces'][1,1,2],
                           L_aux_N=x['forces'][0,2,2],R_aux_N=x['forces'][1,2,2],
                           L_foot_gap_mm=1000*x['foot_gap'][0],R_foot_gap_mm=1000*x['foot_gap'][1],
                           pose_L_deg=np.rad2deg(x['psi'][0]),pose_R_deg=np.rad2deg(x['psi'][1]),
                           L_caster_gap_mm=1000*x['caster_gap'][0],R_caster_gap_mm=1000*x['caster_gap'][1],
                           L_reaction_Nm=x['reactions'][0],R_reaction_Nm=x['reactions'][1],
                           friction_use=x['friction'],min_CoP_mm=None if x['cop_margin'] is None else 1000*x['cop_margin'],
                           q_L1=np.rad2deg(q[0,0,0]),q_L2=np.rad2deg(q[0,1,0]),
                           q_R1=np.rad2deg(q[1,0,0]),q_R2=np.rad2deg(q[1,1,0]),
                           **{f'M{j+1}_Nm':v for j,v in enumerate(x['motors'])},
                           **{f'elastic_M{j+1}_Nm':v for j,v in enumerate(x['spring_motor'])}))
    return result


def sweep_post(h):
    el,sole,cx=p.config(h)
    a=p.landing_rows()
    wa=[]
    for ev in a[::max(1,len(a)//70)]:
        hh=ev[0]/1000
        pp=np.deg2rad(ev[1])
        ql=s.m.orientations(np.deg2rad(ev[7:9]))
        for xx in np.arange(-.45,.201,.020):
            qr=p.at_feet(hh,xx,pp,0.)
            if qr is None:
                continue
            q=np.stack((ql,qr[1]))
            v=point(q,hh,pp,el,sole,cx,('WA','E'),air_model='cam')
            if not v:
                continue
            if v[3]['forces'][0,2,2]<1.:
                continue
            wa.append(v)
    wa.sort(key=lambda x:p.score(x[3]))
    return dict(sampled_raw=len(a),force_balanced=len(wa),
                best=None if not wa else serialize(wa[:4]))


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    report={}
    for h in (397,450):
        el,sole,cx=p.config(h)
        report[h],connected,ref=unload_gate(h)
        if connected:
            report[h].update(unload=summarize(connected),law=asdict(ref),
                             start=serialize(connected[:1])[0],end=serialize(connected[-1:])[0])
            s.m.r2.csv_rows(s.OUT/f'{h}mm_左脚卸载接合.csv',serialize(connected))
        s.m.r2.csv_rows(s.OUT/f'{h}mm_收纳约束边界.csv',staged_reaction(h))
        report[h]['later_contact']=sweep_post(h)
        print(h,{k:v for k,v in report[h].items() if k not in ('later_contact','start','end')},
              report[h]['later_contact']['force_balanced'],flush=True)
        (s.OUT/'分阶段卸载与接地节点.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
