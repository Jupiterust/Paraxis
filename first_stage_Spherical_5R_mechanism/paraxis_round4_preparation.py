"""Local constrained optimization of single support and wheels-assisted preparation."""

from dataclasses import asdict, replace
import json

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc

import paraxis_round4_lateral as l
import paraxis_round4_support as s


def solve_one(sc,x):
    g=l.geometry(x,sc)
    r=s.static_state(g,sc)
    mass=sc.mass*l.s.m.G
    # In static single support with gravity as the only external load, the
    # only net force is vertical and its pressure centre is the actual COM.
    diff=np.r_[r['cg'][:2]-r['feet'][1,:2],-.05]
    wrench=np.cross(diff,[0.,0.,mass])
    motor=r['gravity'].copy()
    motor[1]+=r['dec'][1]@(mass*r['J'][1,3,2]+wrench@r['AA'][1])
    return -motor.flatten(),g


def minimum_motor(sc,starts,maxiter=85):
    valid=[]
    def spec(v):
        T,g=solve_one(sc,v[:7])
        local=l.sole_projection(g['com'][0],sc)
        return np.r_[g['error'][0,:-1],.087-abs(local[0]),sc.width/2-.003-abs(local[1]),v[-1]-abs(T)]
    for x in starts:
        torq,_=solve_one(sc,x)
        y=np.r_[x,max(abs(torq))]
        out=minimize(lambda v:v[-1],y,bounds=[*l.LIMITS,(0.,80.)],constraints={'type':'ineq','fun':spec},
                     method='SLSQP',options=dict(maxiter=maxiter,ftol=1e-8,eps=2e-6))
        T,g=solve_one(sc,out.x[:7])
        if spec(out.x).min() >= -1.e-6 and g['reg'][0]:
            valid.append((max(abs(T)),out.x[:7],T))
    if not valid:
        return dict(starts=len(starts),solutions=0)
    v,x,T=min(valid,key=lambda u:u[0])
    g=l.geometry(x,sc)
    st=s.static_state(g,sc)
    B=s.support(st,sc,level='B',normal=(0.,None),want=None)
    p=s.independent_layer(sc,x)
    edge=l.sole_projection(g['com'][0],sc)
    return dict(starts=len(starts),solutions=len(valid),motor_min_Nm=float(v),other_check_Nm=None if not B else float(abs(B['torque']).max()),
                actual_theta_deg=float(abs(np.rad2deg(g['q'][...,1])-90).max()),world_com_mm=(1000*g['com'][0]).tolist(),
                COP_rel_mm=(1000*edge).tolist(),x=x.tolist(),motors=T.tolist(),comparison=p)


def geometric_reverse(sc,reference,theta_list):
    p=np.array(reference)
    bounds=l.LIMITS.copy()
    for angle in theta_list:
        active=replace(sc,theta=angle)
        fun=lambda x:l.geometry(x,active)['error'][0]
        v=minimize(lambda x:l.loss(x,active),p,bounds=bounds,method='SLSQP',
                   constraints=dict(type='ineq',fun=fun),options=dict(maxiter=80,ftol=1e-8))
        b=l.geometry(v.x,active)
        if b['reg'][0] and b['error'].min()>-1e-7 and l.loss(v.x,active)<0:
            return angle,v.x
    return None,p


def wheel_test(sc,cloud,kind,roll_limit=.25,cap=11.16):
    """Search anchored feet / zero-load wheel contact with positive support margins."""
    points=l.geometry(cloud,sc)
    valid=points['reg']&(points['error']>=-1e-8).all(axis=1)
    obj=points['w'][:,0,2] if kind=='W' else points['a'][:,0,2]
    com=points['com']
    tiny=1000*max(.087-abs(sc.stagger)/2,.005)
    pick=np.argsort(np.where(valid,obj+np.maximum(0.,abs(com[:,0])-.087),5.))[:7]
    candidates=[]
    for index in pick:
        def constraint(x):
            g=l.geometry(x,sc)
            c=g['com'][0]
            floor=(g['w'] if kind=='W' else g['a'])[0,0,2]
            return np.r_[g['error'][0],.087-abs(c[0]),sc.foot_track/2+sc.width/2-.003-abs(c[1])]
        def objective(x):
            g=l.geometry(x,sc)
            return (g['w'] if kind=='W' else g['a'])[0,0,2]
        d=l.LIMITS.copy()
        d[2]=[-roll_limit,roll_limit]
        results=minimize(objective,np.clip(cloud[index],d[:,0],d[:,1]),bounds=d,method='SLSQP',
                         constraints=dict(type='ineq',fun=constraint),options=dict(maxiter=65,ftol=1e-8))
        g=l.geometry(results.x,sc)
        if constraint(results.x).min()>-1e-7 and g['reg'][0]:
            candidates.append((objective(results.x),results.x))
    if not candidates:
        return dict(height_mm=1000*sc.height,kind=kind,best_gap_mm=None,starts=len(pick))
    wheel,x=min(candidates,key=lambda v:v[0])
    state=s.static_state(l.geometry(x,sc),sc)
    b=s.support(state,sc,level='B',want=None)
    c=s.support(state,sc,level='C',want=None)
    d=s.support(state,sc,level='D',want=None)
    extra=None
    if wheel<2.e-6 and c:
        extra=s.support(state,sc,loads=(f'E{kind}','E'),level='C',want=(0,1 if kind=='W' else 2,1))
    return dict(height_mm=1000*sc.height,kind=kind,best_gap_mm=1000*float(wheel),starts=len(pick),
                selected_pose=x.tolist(),com_mm=(1000*state['cg']).tolist(),
                initially_balanced_B=b is not None,initially_balanced_C=c is not None,real_hinge_D=d is not None,
                peak_torque_Nm=float(max(abs(b['torque']))) if b else None,
                extra_max_normal_N=float(extra['loads'][0,1 if kind=='W' else 2]) if extra else None)


def rocker_bound():
    # Contact edge is fixed in world, and E follows the actual foot rotation.
    rows=[]
    for sole in ((.09,.09),(.15,.03)):
        for limit in (15,25,35,50,65,90):
            angle=np.deg2rad(limit)
            values=np.linspace(-angle,angle,601)
            pivot=np.where(values>=0.,-sole[0],sole[1])
            shift=pivot*(1-np.cos(values))-.05*np.sin(values)
            rows.append(dict(heel_mm=1000*sole[0],toe_mm=1000*sole[1],pitch_deg=limit,
                             E_back_mm=1000*shift.min(),E_forward_mm=1000*shift.max(),
                             both_lim_mm=1000*(shift.max()-shift.min()),
                             required_stagger_mm=308.4))
    return rows


def main():
    rows=json.loads((l.OUT/'P0_姿态与敏感性.json').read_text('utf-8'))
    q=qmc.Sobol(7,scramble=True,seed=821).random_base2(11)
    cloud=qmc.scale(q,l.LIMITS[:,0],l.LIMITS[:,1])
    bank=[l.Scenario(),l.Scenario(.3,.3,.14,10.,.7),
          l.Scenario(.20,.20,.18,5.,.8),l.Scenario(.4,.4,.18,20.,.6),
          l.Scenario(.25,.25,.14,10.,.60),replace(l.Scenario(),height=.70),replace(l.Scenario(),height=.60)]
    decisions=[]
    for sc in bank:
        near=sorted(rows,key=lambda r:sum(abs(r.get(k,v)-v) for k,v in asdict(sc).items()))
        g=l.geometry(cloud,sc)
        ok=np.flatnonzero(g['reg']&(g['error']>=-1e-8).all(axis=1))
        nearest=ok[np.argsort(np.max(abs(l.sole_projection(g['com'][ok],sc))-[.087,sc.width/2-.003],axis=1))[:2]]
        starts=[np.array(z['pose']) for z in near[:4]]+list(cloud[nearest])
        hit=minimum_motor(sc,starts)
        decisions.append(dict(**asdict(sc),result=hit))
        print('single',sc.track,sc.height,hit.get('motor_min_Nm'),flush=True)
    tracks=[]
    small=np.vstack((np.zeros(7),[.04,0.,0.,0.,0.,0.,0.],cloud))
    for h in (.80,.70,.60,.55,.50,.45,.40):
        for mode in ('W','A'):
            result=wheel_test(replace(l.Scenario(),height=h),small,mode)
            tracks.append(result)
            print('touch',h,mode,result['best_gap_mm'],result.get('extra_max_normal_N'),flush=True)
    (l.OUT/'P0_单足最小电机与提前支持.json').write_text(
        json.dumps(dict(singles=decisions,alternate=tracks,rocker=rocker_bound()),ensure_ascii=False,indent=2),'utf-8')
    l.s.m.r2.csv_rows(l.OUT/'P0_无滑移足边滚动边界.csv',rocker_bound())


if __name__=='__main__':
    main()
