"""Compare finite transition shape, cam load and fixed-geometry contact balance."""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import paraxis_round4_joint as j
import paraxis_round4_reference as prev
import paraxis_round5_loads as out
import paraxis_staged_foot as s


def characteristic(e):
    d1,d2=(1.5,6.) if e.smooth_order==1 else (1.875,10./np.sqrt(3))
    return np.array([d1,d2])*np.array([abs(e.schedule_gain)/e.schedule_width,
                                     abs(e.schedule_gain)/e.schedule_width**2])


def coordinate(st, e, leg):
    if e.schedule_source=='OC':
        a=s.reference(st,s.Elastic(1.,0.,0.,1.))[0][leg]
    else:
        a=st['angle'][leg]
    return a if e.trigger_world else a-st['pitch']


def tune(base,width_factor,anchor,leg,shift=0.):
    a=coordinate(anchor['config'],base,leg)
    v=np.clip((a-base.schedule_start)/base.schedule_width,0.,1.)
    val=s.smooth_reference(v,base.schedule_width,1)[0]
    use=brentq(lambda t:s.smooth_reference(t,1.,2)[0]-val,0.,1.)
    width=base.schedule_width*width_factor
    start=a-width*use+shift
    # Preserve the CE stow interval and compare the same profile continuity.
    return replace(base,schedule_width=width,schedule_start=start,smooth_order=2)


def ref_loads(rows, law, sole, cm, label):
    frames=[]
    for i, r in enumerate(rows):
        st=r['config']
        used=law(r)
        e=used if isinstance(used,tuple) else (used,used)
        refs,dr=s.reference(st,used)
        keep=tuple(l for l in range(2) if 'E' in r['mode'][l])
        free=s.airborne(st,r['h'],used,sole,cm,r['air'],r['z'],skip=keep)
        if free is None:
            continue
        for leg in range(2):
            a=e[leg]
            t=np.clip((coordinate(st,a,leg)-a.schedule_start)/a.schedule_width,0.,1.)
            rate=a.schedule_gain*s.smooth_reference(t,a.schedule_width,a.smooth_order)[1]
            h2=60.*t*(1.-t)*(1.-2.*t) if a.smooth_order==2 else 6.*(1.-2.*t)
            second=a.schedule_gain*h2/a.schedule_width**2 if 0.<t<1. else 0.
            M=-a.stiffness*(free[0][leg]-refs[leg]-a.rest)
            drv=st['decode'][leg]@(M*dr[leg])
            frames.append(dict(design=label,step=i,stage=r['tag'],leg='LR'[leg],
                               cam_slope=rate,cam_curvature_per_rad=second,foot_spring_Nm=M,
                               cam_source_reaction_Nm=M*rate,reference_motor_peak_Nm=abs(drv).max(),
                               foot_stow_reaction_Nm=free[1][leg]))
    return frames


def main():
    rows,sole,cm=j.records()
    base=prev.installed_pair(rows[-1]['law'],1.)
    left_gate=next(r for r in rows if r['tag']=='lift_L')
    right_gate=next(r for r in rows if r['tag']=='roll')
    report={}
    traces=[]
    cases=[('C1_cubic',base)]
    for w in (.90,1.,1.10,1.25,1.50):
        cases.append((f'C2_quintic_width_{w:g}',tuple(tune(e,w,g,k) for k,(e,g) in enumerate(zip(base,(left_gate,right_gate))))))
    for name,pair in cases:
        law=lambda r:prev.law_for_row('mirror',r,pair)
        trace=ref_loads(rows,law,sole,cm,name)
        traces.extend(trace)
        chosen=[dict(r,law=law(r)) for r in rows]
        summary,_=j.solve(chosen,sole,cm)
        report[name]=dict(transitions=[dict(order=a.smooth_order,start_rad=a.schedule_start,width_rad=a.schedule_width,
                     first_and_second_derivative_caps=characteristic(a),
                     stow_first_and_second_derivative_caps=characteristic(replace(a,schedule_gain=a.stow_gain,
                                                                                schedule_width=a.stow_width))) for a in pair],
                     max_abs_reference_source_torque_Nm=max(abs(a['cam_source_reaction_Nm']) for a in trace),
                     max_abs_reference_motor_component_Nm=max(a['reference_motor_peak_Nm'] for a in trace),
                     max_abs_stow_Nm=max(abs(a['foot_stow_reaction_Nm']) for a in trace),fixed_path=summary)
        if name in ('C1_cubic','C2_quintic_width_1.25'):
            from_394=out.read_frames('397mm_首触与镜像参考联合_CoP5_mu45.csv')
            stage_rows={}
            for rr in rows:
                stage_rows.setdefault(rr['tag'],[]).append(rr)
            recreated=[]
            for rr in from_394:
                tag=rr['stage']
                z=float(rr['progress'])
                states=stage_rows[tag]
                base_row=min(states,key=lambda a:abs(a['progress']-z))
                # Identical progress selects its stored loads. Midpoint load
                # references are interpolated only when defined at both ends.
                a=max((a for a in states if a['progress']<=z+1.e-10),key=lambda a:a['progress'],default=base_row)
                b=min((a for a in states if a['progress']>=z-1.e-10),key=lambda a:a['progress'],default=base_row)
                frac=(z-a['progress'])/(b['progress']-a['progress']) if b['progress']>a['progress'] else 0.
                mode=(rr['L_mode'],rr['R_mode'])
                q=np.deg2rad([[[float(rr[f'q_{leg}{g+1}']),float(rr[f'theta_{leg}{g+1}_deg'])]
                               for g in range(2)] for leg in 'LR'])
                normal={h:a['normal'][h]+frac*(b['normal'][h]-a['normal'][h])
                        for h in a['normal'].keys()&b['normal'].keys()}
                st=s.prepare(j.p.d,q,np.deg2rad(float(rr['pitch_deg'])))
                recreated.append(dict(base_row,h=float(rr['height_mm'])/1000,config=st,mode=mode,progress=z,
                                      z=a['z']+frac*(b['z']-a['z']),normal=normal,law=law(base_row)))
            reduced,solution=j.solve(recreated,sole,cm,edge=.005,mu=.45)
            report[name]['refined394_mu45_CoP5']=reduced
            if solution:
                out.write_csv(f'394mm_{name}_联合逐帧.csv',solution)
        print(name,report[name],flush=True)
    out.write_json('C1与C2参考函数对照.json',report)
    out.write_csv('C1与C2参考端载荷逐帧.csv',traces)


if __name__=='__main__':
    main()
