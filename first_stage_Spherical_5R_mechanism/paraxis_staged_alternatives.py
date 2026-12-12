"""Independent body-reference path optimization and spatial closure checks."""

from dataclasses import replace
import json

import numpy as np
from scipy.stats import qmc

import paraxis_contact_connection as c
import paraxis_staged_paths as p
import paraxis_staged_foot as s
import paraxis_wheel_compliance as w
from support_footwheel_b2 import first_contact_states


def body_path():
    """Keep the same level body through a fresh fixed-foot geometry search."""
    cloud=qmc.Sobol(4,scramble=True,seed=772).random_base2(14)
    raw=list(first_contact_states(p.d.row,'W',np.arange(390.,471.,2.),np.array([0.]),40.))
    ep=np.concatenate(raw)
    ids=np.minimum((cloud[:,0]*len(ep)).astype(int),len(ep)-1)
    t=np.linspace(0,1,31)[None,:]
    hh=ep[ids,0]/1000
    spread=.20+.23*cloud[:,1]
    xx=ep[ids,2]/1000-spread/2.
    start=-.09+.15*cloud[:,2]
    x=start[:,None]+(xx-start)[:,None]*t+(cloud[:,3,None]-.5)*.12*4*t*(1-t)
    h=.80+(hh-.8)[:,None]*t
    zeros=np.zeros_like(h)
    _,gap,ok,gam,cx=s.f.batch_poses(p.d,h,x,zeros,spread[:,None])
    keep=ok.all(axis=1)&(gap.min(axis=(1,2,3))>-1e-7)&(abs(gam-p.k.BASE_ANGLES).max(axis=(1,2,3))<=40.)
    cases=np.flatnonzero(keep)
    costs=abs(hh-.45)+.2*abs(spread-.310)+.04*np.max(abs(cx-x),axis=1)
    cases=cases[np.argsort(costs[cases])]
    results=[]
    for idx in cases[:130]:
        tt=np.linspace(0,1,101)
        heights=.80+(hh[idx]-.8)*tt
        shift=start[idx]+(xx[idx]-start[idx])*tt+(cloud[idx,3]-.5)*.12*4*tt*(1-tt)
        # Reference is a passive geometry relation to the (level) chassis. It
        # takes the hip reaction moment, p.static solves the resultant.
        if len(results)>=8:
            break
        for variant,label in ((397,'centred'),(450,'offset')):
            eg,sole,cm=p.config(variant)
            rows=[]
            for i,(z,cg) in enumerate(zip(heights,shift)):
                q=p.at_feet(z,cg,0.,spread[idx])
                v=c.point(q,z,0.,eg,sole,cm,('E','E') if i<len(tt)-1 else ('EW','E'),
                          body_sole=True,normal={(0,1):0.})
                if v is None:
                    break
                rows.append(v)
            if len(rows)!=len(tt):
                continue
            q,he,pi,_,_=rows[-1]
            v=c.point(q,he,pi,eg,sole,cm,('EW','E'),body_sole=True,normal={(0,1):29.43})
            if v is None:
                continue
            rows.append(v)
            results.append((abs(he-.45),c.summarize(rows)['max_motor_Nm'],variant,spread[idx],rows))
    report=dict(samples=len(cloud),geometry_pass=len(cases),verified=len(results))
    if results:
        _,_,variant,spread,rows=min(results,key=lambda v:(v[0],v[1]))
        s.m.r2.csv_rows(s.OUT/'机身水平参考_重新优化.csv',c.serialize(rows))
        report.update(foot_profile=variant,spacing_mm=1000*spread,performance=c.summarize(rows),
                      touch_height_mm=1000*rows[-1][1])
    return report


def spatial():
    """Motion audit using revolute twists in a closed 4R stage."""
    pts=np.array([[0.,0.,0.],[.35,0.,-.26],[.35,0.,-.16],[0.,0.,.10]])
    axis=np.array([0.,1.,0.])
    ranks=[]
    for detune in (0.,.5,2.,5.):
        axes=np.broadcast_to(axis,(4,3)).copy()
        offset=np.deg2rad(detune)
        axes[2]=[np.sin(offset),np.cos(offset),0.]
        M=np.column_stack((-np.cross(axes,pts),axes)).T
        sig=np.linalg.svd(M,compute_uv=False)
        ranks.append(dict(axis_mismatch_deg=detune,rank=int(np.sum(sig>1e-9)),
                          infinitesimal_dof=4-int(np.sum(sig>1e-9)),singular_values=sig.tolist()))
    q=np.deg2rad([-54.,80.])
    gaps=[]
    for angle in (-8.,-5.,0.,5.,8.):
        pose=s.m.orientations(np.tile(q,(2,1)),[np.deg2rad(angle)]*2)
        st=s.prepare(p.d,pose,0.)
        line=st['xyz'][0,3]-st['xyz'][0,0]
        gaps.append(dict(plane_roll_deg=angle,
                         ce_plane_lateral_mm=1000*line[1],
                         ce_normal_mismatch_deg=np.rad2deg(np.arccos(np.clip(-st['n'][0,1],-1,1))),
                         theta_nominal_error_deg=float(abs(np.rad2deg(pose[:,:,1])-90).max())))
    return dict(parallel_rrrr=ranks,ce_plane_samples=gaps)


def reoptimized_references():
    terminal=w.terminal_state(p.d,None)[1]
    wheel_end=s.prepare(p.d,terminal['q'],terminal['pitch'])
    common=qmc.Sobol(4,scramble=True,seed=160).random_base2(5)
    result={}
    for h in (397,450):
        _,sole,cx=p.config(h)
        seeds=json.loads((s.f.OUT/f'N0372_路径种子.json').read_text('utf-8'))
        target=39 if h==397 else 20
        ranked=sorted(seeds,key=lambda v:abs(v[2]-h/1000)+.18*abs(v[1]-.31))[:40]
        report={}
        for kind in ('CE','OC','CE_OC'):
            ok=[]
            cases=[]
            for a,b,cg,e0 in common:
                ce,oc={'CE':(1.,0.),'OC':(0.,-1.-1.5*a),'CE_OC':(.10+.90*a,-.15-1.6*b)}[kind]
                e=s.Elastic(2.+11.*cg,0.,ce,oc)
                ref,_=s.reference(wheel_end,e)
                e=replace(e,rest=-ref[0]+np.deg2rad(-5+8*e0))
                ret=s.airborne(wheel_end,.45,e,sole,cx,'free')
                if ret[-1].min()*1000>=target:
                    cases.append(e)
            coarse=0
            for scenario in ranked:
                q,hh,_,pitch,_,valid=s.f.expand(p.d,scenario,9)
                if not valid:
                    continue
                ending=s.prepare(p.d,q[-1],pitch[-1])
                start=s.prepare(p.d,q[0],pitch[0])
                for e in cases:
                    end=s.statics(ending,hh[-1],e,sole,cx,('EW','E'),normal={(0,1):0.},edge=.004,mu=.52)
                    if not end:
                        continue
                    pre=s.statics(start,hh[0],e,sole,cx,('E','E'),normal={(0,1):0.},edge=.004,mu=.52)
                    if not pre:
                        continue
                    coarse+=1
                    qf,hf,_,pf,_,valid=s.f.expand(p.d,scenario,101)
                    if not valid:
                        continue
                    rows=[]
                    for i,(a,b,v) in enumerate(zip(qf,hf,pf)):
                        out=c.point(a,b,v,e,sole,cx,('E','E') if i<100 else ('EW','E'),
                                    normal={(0,1):0.},edge=.004,mu=.52)
                        if not out:
                            break
                        rows.append(out)
                    if len(rows)!=101:
                        continue
                    b=c.point(qf[-1],hf[-1],pf[-1],e,sole,cx,('EW','E'),normal={(0,1):29.43},edge=.004,mu=.52)
                    if b:
                        rows.append(b)
                        ok.append((c.summarize(rows)['max_motor_Nm'],e,rows,scenario))
                        break
                if len(ok)>=3:
                    break
            report[kind]=dict(geometries=len(ranked),spring_refs=len(cases),endpoints_pass=coarse,dense_pass=len(ok))
            if ok:
                _,ee,rows,scenario=min(ok,key=lambda a:a[0])
                s.m.r2.csv_rows(s.OUT/f'{h}mm_{kind}_重新优化弹性参考.csv',c.serialize(rows))
                report[kind].update(law=ee.__dict__,profile=scenario,performance=c.summarize(rows))
        result[h]=report
    return result


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    report=dict(spatial=spatial(),horizontal_body=body_path(),reoptimized_elastic=reoptimized_references())
    print(report,flush=True)
    (s.OUT/'机身参考重优化与空间闭环.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
