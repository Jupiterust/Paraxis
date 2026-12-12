"""Compare fixed and configuration-dependent foot spring references."""

from dataclasses import asdict, replace
import csv
import json

import numpy as np
from scipy.stats import qmc

import paraxis_staged_foot as s
import paraxis_staged_paths as p
import paraxis_wheel_compliance as w


def flat_terminal():
    recover=w.terminal_state(p.d,None)[1]
    return s.prepare(p.d,recover['q'],recover['pitch'])


def sweep_models(h,states,term):
    prototype,sole,cx=p.config(h)
    opts=qmc.Sobol(3,scramble=True,seed=170+h).random_base2(7)
    base=[]
    for kind in ('CE','OC','CE_OC','body','config'):
        for a,b,c in opts:
            if kind=='CE':
                e=s.Elastic(2.+10*a,-.4+2.4*b,1.,0.)
            elif kind=='OC':
                e=s.Elastic(2.+10*a,-2.8+5.6*b,0.,-1.+2.*c)
            elif kind=='CE_OC':
                e=s.Elastic(2.+10*a,-2.+4*b,c,1.-c)
            elif kind=='body':
                e=s.Elastic(2.+10*a,-1.5+3.*b,0.,0.,-2.+4*c)
            else:
                e=replace(prototype,schedule_gain=-1.2-0.31*a, schedule_start=-.21+.035*b,
                          schedule_width=.135+.045*c)
            angle,_,_,stable,gaps=s.airborne(term,.45,e,sole,cx,'free')
            n=0
            ranked=[]
            for i,(st,hh) in enumerate(states):
                modes=('EW','E') if i>=len(states)-2 else ('E','E')
                v=29.43 if i==len(states)-1 else 0.
                ans=s.statics(st,hh,e,sole,cx,modes,normal={(0,1):v})
                if ans:
                    n+=1
                    ranked.append((np.max(abs(ans['motors'])),ans['friction'],ans['cop_margin']))
            rows=np.array(ranked)
            base.append(dict(reference=kind,**asdict(e),hold_passes=n,hold_points=len(states),
                             terminal_clear_mm=1000*float(gaps.min()),
                             terminal_pitch_deg=float(np.rad2deg(angle[0])),min_curvature=float(min(stable)),
                             peak_Nm=float(rows[:,0].max()) if n else None,
                             friction_max=float(rows[:,1].max()) if n else None,
                             cop_margin_mm=1000*float(rows[:,2].min()) if n else None))
    return base


def quantities(st,h,e,sole,cx,mode,clear=0.):
    a=s.airborne(st,h,e,sole,cx,mode,clear=clear)
    if a is None:
        return None
    angles,react,grads,stability,clearance=a
    refs,drefs=s.reference(st,e)
    elastic=e.stiffness*(angles-refs-e.rest)
    tm=[]
    for leg in range(2):
        v=elastic[leg]*(drefs[leg]-grads[leg])
        v-=s.FOOT_MASS*s.m.G*s.foot_coords(angles[leg],cx)[0]*grads[leg]
        tm.extend(-st['decode'][leg]@v)
    return dict(model=mode, clear_target_mm=1000*clear, foot_com_x_mm=1000*cx,
                absolute_foot_pitch_deg=np.rad2deg(angles).tolist(),
                relative_foot_pitch_deg=np.rad2deg(st['angle']-angles).tolist(),
                reaction_Nm=react.tolist(), clearance_mm=(1000*clearance).tolist(),
                spring_foot_Nm=(-elastic).tolist(), equilibrium_curvature=stability.tolist(),
                peak_pitch_system_motor_reaction_Nm=float(abs(np.array(tm)).max()))


def fixed_and_air(h,shape,term):
    el,sole,cx=p.config(h)
    old=w.path_geometry(p.d,shape,81)
    states=[(s.prepare(p.d,x['q'],x['pitch']),x['body_height']) for x in old]
    spread=[0,10,20,30,40,50,60,70,80]
    found=sweep_models(h,states[::10]+[states[-1]],term)
    # Check representative COM guesses; real part still lacks a measured property.
    a=[]
    for xx in sorted(set([cx,-sole[0]*.5,0.,.02])):
        for mode in ('free','horizontal','limit','cam','oc_cam','body'):
            for clearance in ((.02,.039) if mode in ('limit','cam','oc_cam') else (0.,)):
                ret=quantities(term,.450,el,sole,xx,mode,clearance)
                if ret is not None:
                    a.append(ret)
    higher=[]
    for val in found:
        if val['hold_passes']!=val['hold_points'] or val['terminal_clear_mm']<39.:
            continue
        spec={k:val[k] for k in asdict(el)}
        em=s.Elastic(**spec)
        inward=[]
        for i,(st,hh) in enumerate(states):
            mode=('EW','E') if i==len(states)-1 else ('E','E')
            r=s.statics(st,hh,em,sole,cx,mode,normal={(0,1):0.})
            if not r:
                break
            inward.append(r)
        if len(inward)<len(states):
            continue
        st,hh=states[-1]
        last=s.statics(st,hh,em,sole,cx,('EW','E'),normal={(0,1):29.43})
        if not last:
            continue
        higher.append(dict(**spec,peak_motor_Nm=float(max(abs(x['motors']).max() for x in (*inward,last))),
                           highest_friction=float(max(x['friction'] for x in (*inward,last))),
                           minimum_cop_mm=float(1000*min(x['cop_margin'] for x in (*inward,last))),
                           terminal=quantities(term,.450,em,sole,cx,'free')))
    incl=[]
    for mode in ('body','horizontal'):
        for hhh in np.linspace(.8,.45,21):
            choices=[]
            for x in np.linspace(-.08,.16,32):
                q=p.at_feet(hhh,x,0.,shape[1])
                v=p.evaluate(q,hhh,0.,el,sole,cx,('E','E'),body_sole=True)
                if v:
                    choices.append(float(max(abs(v['motors']))))
            incl.append((mode,hhh,min(choices,default=None)))
    return dict(airborne=a,dense_pass=higher,staged_flat_levels=incl,cx_mm=1000*cx),found


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    term=flat_terminal()
    summary={}
    for h,shape in p.specs.items():
        summary[h],grid=fixed_and_air(h,shape,term)
        s.m.r2.csv_rows(s.OUT/f'{h}mm_弹性参考扫查.csv',grid)
        categories={a:dict(total=sum(x['reference']==a for x in grid),
                         touch_pass=sum(x['reference']==a and x['hold_passes']==x['hold_points'] for x in grid),
                         both20=sum(x['reference']==a and x['hold_passes']==x['hold_points'] and x['terminal_clear_mm']>=20 for x in grid),
                         both39=sum(x['reference']==a and x['hold_passes']==x['hold_points'] and x['terminal_clear_mm']>=39 for x in grid))
                    for a in ('CE','OC','CE_OC','body','config')}
        summary[h]['counts']=categories
        print(h,categories,len(summary[h]['dense_pass']),flush=True)
    (s.OUT/'参考与空载平衡汇总.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
