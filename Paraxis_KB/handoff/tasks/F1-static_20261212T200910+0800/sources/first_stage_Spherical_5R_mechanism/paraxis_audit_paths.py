"""Replay original 15 kg spatial path proposals and pre-B planar baseline."""

from collections import Counter
import json

import numpy as np
from scipy.stats import qmc

import paraxis_audit_history as audit
import paraxis_contact_paths as paths
import paraxis_contact_model as m
import search_footwheel as k


PROJECTED_3D=('motor_CPE','motor_DP','mainwheel_DP','mainwheel_OC','mainwheel_OD','motor_mainwheel',
              'mainwheel_foot_disk','caster_mainwheel','caster_DP','motor_caster','caster_OD',
              'caster_foot_disk','DP_foot_disk')


def distance_components(d,q):
    points,_,_=m.leg_geometry(d,q)
    c,b,p,e,w,a=np.moveaxis(points,-2,0)
    def norm(x): return np.linalg.norm(x,axis=-1)
    def seg(point,low,high):
        delta=high-low
        t=np.clip(np.sum((point-low)*delta,axis=-1)/np.maximum(np.sum(delta*delta,axis=-1),1.e-10),0.,1.)
        return norm(point-low-t[...,None]*delta)
    z=np.zeros_like(c)
    ca=c*.084562/d.lengths[0]
    ba=b*.084562/d.lengths[1]
    r,ra=d.radius,d.aux_radius
    return np.stack((seg(z,c,e)-.060,seg(z,b,p)-.060,seg(w,b,p)-r-.007,seg(w,ca,c)-r-.007,
                     seg(w,ba,b)-r-.007,norm(w)-r-.053,norm(w-e)-r-.05,norm(a-w)-ra-r,
                     seg(a,b,p)-ra-.007,norm(a)-ra-.053,seg(a,ba,b)-ra-.007,norm(a-e)-ra-.05,seg(e,b,p)-.057),axis=-1)


def below(name,d,seq):
    counted=[]
    reasons=Counter()
    first_pairs=Counter()
    originals=(paths.solve_flat,m.gaps_for,m.spherical,m.kinematic_clearance)
    state={}
    def closed(*arg,**kw):
        value,ok=originals[0](*arg,**kw)
        if not np.all(ok):
            state['reason']='lower_circle_closure'
        return value,ok
    def gaps(*arg,**kw):
        value=originals[1](*arg,**kw)
        state['last_height']=value[0]
        if not value[-1].all() or not (.38<=value[0]<=.90):
            state['reason']='branch_or_height'
        return value
    def spherical(q,d):
        val=originals[2](q,d)
        A=abs(np.rad2deg(q[...,1])-90).max()>d.theta_limit
        B=abs(np.rad2deg(val[0])).max()>d.phi_limit+1e-6
        if state.get('reason') is None and not np.isfinite(val[0]).all():
            state['reason']='spherical_nonfinite'
        if state.get('reason') is None and (A or B):
            state['reason']='theta_and_drive' if A and B else 'theta' if A else 'drive'
        return val
    def clearance(design,q):
        distance=originals[3](design,q)
        if distance<0:
            values=distance_components(design,q).min(axis=0)
            assert abs(values.min()-distance)<1.e-9
            state['reason']='projected_clearance'
            state['constraints']=[n for n,x in zip(PROJECTED_3D,values) if x<0]
        return distance
    paths.solve_flat,m.gaps_for,m.spherical,m.kinematic_clearance=closed,gaps,spherical,clearance
    try:
        for index,sample in enumerate(seq):
            state.clear()
            v=paths.path(d,15.,sample,21)
            reason='passed' if v is not None else state.get('reason','unknown')
            reasons[reason]+=1
            first_pairs[tuple(state.get('constraints',()))]+=int(reason=='projected_clearance')
            counted.append(dict(candidate=name,index=index,result=reason,
                first_negative_pairs='|'.join(state.get('constraints',())),last_height_m=state.get('last_height')))
    finally:
        paths.solve_flat,m.gaps_for,m.spherical,m.kinematic_clearance=originals
    return dict(reasons=reasons,projected_first_flags={'|'.join(k):v for k,v in first_pairs.items() if k}),counted


def main():
    archived=json.loads((m.OUT/'第三轮_双腿路径与力平衡.json').read_text('utf-8'))
    presets=paths.parameters()
    tally={}
    rows=[]
    for key,d in paths.read_designs().items():
        item,logs=below(key,d,presets)
        assert item['reasons']['passed']==archived[key]['search']['geometric_trials'],(key,item)
        tally[key]=item
        rows.extend(logs)
        print(key,item,flush=True)
    audit.emit('第三轮_既有空间轨迹首个失败原因.json',tally)
    audit.report_csv('第三轮_既有空间轨迹逐条失败.csv',rows)
    sA=json.loads((k.OUT/'全局搜索统计.json').read_text('utf-8'))
    pts=qmc.scale(qmc.Sobol(10,scramble=True,seed=436).random_base2(19),k.BOUNDS[:,0],k.BOUNDS[:,1])
    saved,counts=k.screen_samples(pts)
    assert counts.tolist()==sA['counts']
    np.testing.assert_allclose(saved,np.load(k.OUT/'全局候选.npy'),atol=2.e-9,rtol=0.)
    audit.emit('前置自平衡草案_投影硬软对照.json',dict(historical_counts=counts,
        premise='different self-balancing premise; DP–wheel separated from basic pass and stored, not deleted'))


if __name__=='__main__':
    main()
