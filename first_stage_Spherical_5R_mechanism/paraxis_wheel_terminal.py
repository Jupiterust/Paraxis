"""Wheel-mode trim and asymmetric terrain checks for the suspension study."""

from dataclasses import asdict, replace
import json

import numpy as np
from scipy.optimize import brentq

import paraxis_wheel_compliance as s
from paraxis_wheel_compliance import m, foot, paths


def shifted(d,baseline,config,z):
    h=.45
    roll=0.
    pitch=baseline['pitch']
    original=baseline['angle']
    dims=d.caster_offset
    target=np.array([z/1000.,0.])
    def pose(angles):
        cz=d.aux_radius-h-dims[0]*np.sin(angles)-dims[1]*np.cos(angles)
        ph,ok=paths.solve_flat(d,np.column_stack((cz,angles)),pitch)
        if not ok.all():
            return None
        q=m.orientations(ph)
        if not s.checks(d,q,pitch):
            return None
        return dict(s.raw_pose(d,q,pitch,h),terrain=target)
    if config is None:
        angles=[]
        for leg in (0,1):
            def level(angle):
                test=original.copy()
                test[leg]=angle
                r=pose(test)
                return r['w'][leg,2]+h-target[leg] if r else np.nan
            lo=original[leg]-.05
            hi=original[leg]+.05
            if not (np.isfinite(level(lo)) and np.isfinite(level(hi))) or level(lo)*level(hi)>0:
                return None
            angles.append(brentq(level,lo,hi,xtol=1e-12))
        raw=pose(np.array(angles))
    else:
        options=[]
        def required(angles):
            r=pose(angles)
            result=s.transform_wheels(r,config,h) if r else None
            if not result:
                return None
            st,slider,com,uv=result
            if any(x[1]!='spring' for x in slider):
                return None
            n=np.array([force/u[2] for u,mode,force in slider])
            moments=np.sum(n*(st['w'][:,0]-st['a'][:,0])+(s.MASS*s.G/2)*st['a'][:,0])
            residual=moments-s.MASS*s.G*st['com'][0]
            return residual,r,n
        for l in np.deg2rad(np.linspace(-2.,2.,41)):
            grid=np.deg2rad(np.linspace(-2.,2.,29))
            ref=original+[l,0.]
            last=None
            for pr in grid:
                ev=required(ref+[0.,pr])
                if ev is None:
                    last=None
                    continue
                if abs(ev[0])<1e-8:
                    opt=pr
                elif last is not None and ev[0]*last[1]<0:
                    try:
                        opt=brentq(lambda b:required(ref+[0.,b])[0],last[0],pr,xtol=1e-10)
                    except (TypeError,ValueError):
                        last=(pr,ev[0])
                        continue
                else:
                    last=(pr,ev[0])
                    continue
                val=required(ref+[0.,opt])
                if val:
                    options.append((max(abs(l),abs(opt)),val[1]))
                last=(pr,ev[0])
        if not options:
            return None
        raw=min(options,key=lambda y:y[0])[1]
    ev=s.solve(raw,config)
    if ev is None or max(abs(ev['motors']))>m.RATED or (ev['gaps'][:,0]*1000).min()<20:
        return None
    if np.min(ev['force'][:,1:,2])<=1e-4:
        return None
    use=s.metrics(ev)
    return dict(step_left_mm=z,retuned=True,trim_L_deg=np.rad2deg(raw['angle'][0]-original[0]),
                trim_R_deg=np.rad2deg(raw['angle'][1]-original[1]),**use)


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    d=foot.designs()['N0372']
    configs={
        'rigid':None,'4_15_0':s.Spring(4,15,0),'3_15_5':s.Spring(3,15,5),
        '4_15_5':s.Spring(4,15,5),'4_20_5':s.Spring(4,20,5),
        '4_15_0_E8':s.Spring(4,15,0,0,8),'8_5_5':s.Spring(8,5,5),
        '2_30_0':s.Spring(2,30,0),'4_20_0':s.Spring(4,20,0),'6_15_0':s.Spring(6,15,0)}
    sensitivity={}
    for name,spec in configs.items():
        t=s.terminal_state(d,spec)
        if not t:
            sensitivity[name]=None
            continue
        value,raw=t
        fixed=s.stepped_check(raw,spec)
        tunings=[]
        if name in ('rigid','4_15_0','4_20_0','4_15_0_E8'):
            for step in (-8.,-5.,-2.,2.,5.,8.):
                restore=shifted(d,raw,spec,step)
                tunings.append(restore if restore is not None else dict(step_left_mm=step,retuned=False))
        sensitivity[name]=dict(final=value,steps_fixed=fixed,retuned=tunings)
        print(name,value['compression_L_mm'],value['foot_gap_mm'],[z['retuned'] for z in tunings],flush=True)
    t=s.Spring(4,15,0)
    for extra in (.0,.10,.20,.35):
        raw=s.terminal_state(d,replace(t,added_kg=extra))
        sensitivity[f'mass_{extra}']=None if not raw else raw[0]
    (s.OUT/'轮式终点与单轮地面高差.json').write_text(json.dumps(sensitivity,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
