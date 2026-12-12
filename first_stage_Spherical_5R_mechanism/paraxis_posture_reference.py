"""Foot orientation reference and cascaded parallelogram comparison."""

import json

import numpy as np
from scipy.optimize import brentq

import paraxis_wheel_compliance as s


def bearing_axes(st):
    pts=st['xyz']
    hip=np.array([[0.,-s.m.TRACK/2,0.],[0.,s.m.TRACK/2,0.]])
    first=pts[:,0]-hip
    second=pts[:,3]-pts[:,0]
    return np.arctan2(np.stack((first[:,2],second[:,2]),axis=1),
                      np.stack((first[:,0],second[:,0]),axis=1))


def geometry_check(states,kind):
    carrier=np.asarray([bearing_axes(st) for st in states])
    pitch=np.array([st['pitch'] for st in states])
    ref=pitch if kind=='body' else np.zeros_like(pitch)
    checks=[]
    for row,world in zip(carrier,ref):
        checks.append(row-world)
    relative=np.stack(checks)
    best=[]
    for i in range(2):
        crank=np.deg2rad(np.arange(0,180.))
        included=relative[...,i,None]-crank
        volume=np.abs(np.sin(included))
        # The cascade uses two separate indexing offsets and preserves the
        # angular transmission ratio of +1 independent of the crank offsets.
        every=volume.min(axis=(0,1))
        ix=int(np.argmax(every))
        dot=np.abs(np.cos(included[...,ix]))
        condition=np.sqrt((1+dot)/np.maximum(1-dot,1.e-14))
        best.append(dict(crank_index_deg=int(ix),minimum_one_stage_abs_sin=float(every[ix]),
                         max_unit_column_condition=float(condition.max()),
                         at_90_min_det=float(volume[...,90].min())))
    return best


def feasibility(states,kind,offset=0.):
    checked=0; heights=[]; worst=0.; first_gap=0.
    torque_stack=[]
    for i,st in enumerate(states):
        reference=0. if kind=='ground' else st['pitch']
        ans=s.foot.contact_lp(st,'F2',.09,offset,20.,minimum_joint=True,foot_reference=reference,
                              wheel_force=(0.,0.))
        lowest=(offset*np.sin(reference)-.09*abs(np.sin(reference))-.05*np.cos(reference))
        change=1000*(-lowest-.05)
        heights.append(change)
        if ans and abs(ans['motors']).max()<=s.m.RATED+1e-7:
            checked+=1
            torque_stack.append(float(abs(ans['motors']).max()))
        if i==len(states)-1:
            first_gap=change
        worst=max(worst,180*abs(np.sin(reference)))
    end=states[-1]
    reference=0. if kind=='ground' else end['pitch']
    loaded=s.foot.contact_lp(end,'F2',.09,offset,20.,minimum_joint=True,foot_reference=reference,
                              wheel_force=(s.REACH,0.))
    return dict(approach_passed=checked,total=len(states),max_toe_heel_plane_gap_mm=worst,
                effective_height_shift_at_old_touch_mm=first_gap,
                critical_joint_Nm=max(torque_stack,default=None),
                old_touch_29N_pass=bool(loaded and abs(loaded['motors']).max()<=s.m.RATED+1e-7),
                altered_both_feet_toe_heel_motion_assumed=kind=='body')


def airborne(d,springs):
    outputs={}
    for label,config in (('rigid',None),('elastic',s.Spring(4.,20.,5.))):
        summary,raw=s.terminal_state(d,config)
        out={}
        hinge_height=raw['xyz'][0,3,2]+.45
        alpha=raw['angle'][0]
        for h,coeff in springs.items():
            offset=0 if h==397 else -.06
            neutral=-coeff[1]/coeff[0]
            tilt=alpha-neutral
            def min_corner(pitch):
                return hinge_height-.05*np.cos(pitch)+offset*np.sin(pitch)-.09*abs(np.sin(pitch))
            max_up=brentq(lambda z:min_corner(z)-.02,0.,np.pi/2)
            out[h]=dict(hinge_z_mm=1000*hinge_height,cpe_world_deg=np.rad2deg(alpha),
                        neutral_sole_world_pitch_deg=np.rad2deg(tilt),
                        no_stop_clearance_mm=1000*min_corner(tilt),
                        maximum_nose_up_for_20mm_deg=np.rad2deg(max_up))
        outputs[label]=out
    return outputs


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    d=s.foot.designs()['N0372']
    specs,springs=s.profiles()
    study={}
    for height,shape in specs.items():
        states=s.path_geometry(d,shape,81)
        cases={}
        for kind in ('ground','body'):
            cases[kind]=dict(cascade=geometry_check(states,kind),contact=feasibility(states,kind))
        study[height]=cases
    study['swing_off_ground']=airborne(d,springs)
    (s.OUT/'机械姿态参考与双级平行四边形.json').write_text(json.dumps(study,ensure_ascii=False,indent=2),'utf-8')
    print(study)


if __name__=='__main__':
    main()
