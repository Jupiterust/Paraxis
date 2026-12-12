"""Anchored single-foot tradeoffs and local lift/return probes."""

from dataclasses import replace
from functools import lru_cache

import numpy as np
from scipy.optimize import minimize

import paraxis_round4_lateral as lat
import paraxis_round5_loads as prior
import paraxis_stage_b_ankle as ankle
import paraxis_stage_b_geometry as geo
import paraxis_stage_c_review as phase_c
import paraxis_staged_foot as foot
from paraxis_stage_d_common import CAP, DESIGN, baseline, dump, table


EDGE_M = .005
STANCE_FORCE = np.array([0.,0.,15.*9.81])
PIVOTS = lat.anchors(prior.SC)
ANGLE_TOL = .05
PASSIVE_TOL = .020


def state(pose, candidate, soles=None):
    pivots = PIVOTS if soles is None else soles
    tips = pivots.copy()
    for _ in range(5 if candidate.offset_m else 1):
        g = geo.geometry(DESIGN,pose,prior.SC,tips,mark_only=True)
        angle, axis, origin, delta, mismatch = ankle.decompose(g,candidate)
        tips = pivots+delta
    if not g['reg'][0]:
        return None
    st = geo.state(DESIGN,g,prior.SC)
    st['cg'] += (.18/15.)*np.sum(pivots-g['points'][0,:,3],axis=0)
    closed = max(abs(g['points'][0,:,3]-tips).ravel())
    forces = np.array([[0.,0.,0.],STANCE_FORCE])
    torque = -st['gravity'].copy()
    moments = np.zeros((2,3))
    world = np.zeros((2,3))
    for j in range(2):
        m = np.cross(st['cg']-pivots[j],forces[j])
        world[j]=m
        for k in range(3):
            lever = origin[j,k]
            moments[j,k] = axis[j,k] @ (m-np.cross(lever,forces[j])+
                                         np.cross(ankle.FOOT_CG-lever,ankle.WEIGHT))
        shifted = m+np.cross(pivots[j]-st['xyz'][j,3],forces[j])
        changed_weight = np.cross(pivots[j]+ankle.FOOT_CG-st['xyz'][j,3],ankle.WEIGHT)
        torque[j] -= st['dec'][j] @ (st['J'][j,3].T@forces[j]+st['AA'][j].T@(shifted+changed_weight))
    return g,st,angle,axis,moments,torque.ravel(),closed,world


def pack(pose,candidate,v):
    g,st,a,axis,m,tau,closed,w=v
    cop = (st['cg']-PIVOTS[1])[:2]
    edge = min(.09-abs(cop[0]),.05-abs(cop[1]))
    return dict(pose=pose,topology=candidate.name,CoP_rel_mm=cop*1000,CoP_inset_mm=edge*1000,
                CoP_friction_cone_utilization=0.,ground_resultant_N=STANCE_FORCE,
                peak_joint_Nm=max(abs(tau)),motor_torque_Nm=tau,
                continuous_margin_Nm=CAP-max(abs(tau)),angular_deg=np.rad2deg(a),axis_world=axis,
                window_margin_to_40_deg=40.-max(abs(np.rad2deg(st['phase']))),
                holding_axis_Nm=m,roll_required_Nm=m[1,0],pitch_required_Nm=m[1,1],
                yaw_required_Nm=m[1,2],ankle_closed_residual_mm=1000*closed,moment_about_sole_pivot_Nm=w)


def explore_topology(candidate,seeds,laws):
    @lru_cache(maxsize=16)
    def point(x):
        return state(np.asarray(x),candidate)

    def margins(x,physical):
        v=point(tuple(x))
        if v is None:
            return np.full(17 if physical else 13,-10.)
        g,st,a,axis,m,tau,closed,w=v
        cop=(st['cg']-PIVOTS[1])[:2]
        angle=np.rad2deg(a)
        single=candidate.single_pitch
        allowance=([ANGLE_TOL,ANGLE_TOL] if single else [30.,ANGLE_TOL])
        fit=(np.asarray(allowance)-abs(angle[:,[0,2]]))/10
        if not candidate.pitch_elastic:
            fit=np.ones((2,2))
        out=np.r_[g['error'][0,:5]*[10,10,10,10,1],fit.ravel(),(.09-EDGE_M-abs(cop[0]))*20,
                  (.05-EDGE_M-abs(cop[1]))*20,(.00005-closed)*500,(30.47-max(abs(tau)))/5]
        if physical:
            demand=np.stack([ankle.spring_moment(candidate,a[j],axis[j],j) for j in range(2)])
            if physical=='C2':
                # Installed reference changes at the existing OC/CE coordinates; no free torque input.
                chart=foot.prepare(DESIGN,st['q'])
                ref,_=foot.reference(chart,laws)
                neutral,_=foot.reference(foot.prepare(DESIGN,geo.geometry(DESIGN,ankle.STANCE,prior.SC)['q'][0]),laws)
                for j in range(2):
                    e=laws[j]
                    demand[j,1]=-e.stiffness*(a[j,1]+ankle.STAND_PITCH[j]-e.rest-(ref[j]-neutral[j]))
            err=abs(m[:,:2]-demand[:,:2])
            if single:
                err[:,0]=0.
            return np.r_[out,(PASSIVE_TOL-err).ravel()/2]
        return out

    def score(x,which):
        v=point(tuple(x))
        if v is None:
            return 10000.
        _,st,a,axis,m,tau,closed,_=v
        cop=(st['cg']-PIVOTS[1])[:2]
        c=min(.09-abs(cop[0]),.05-abs(cop[1]))
        if which=='joint': return max(abs(tau))
        if which=='holding': return max(abs(m[1]))+.12*max(abs(tau))
        if which=='CoP': return -600*c+.04*max(abs(tau))
        if which=='Roll': return abs(m[1,0])+.02*max(abs(tau))
        return max(abs(tau))+.35*max(abs(m[1]))-55*c

    tries=[]
    modes = [('joint',None),('holding',None),('CoP',None),('Roll',None),('balanced',None)]
    if candidate.pitch_elastic:
        modes.extend([('balanced','CE'),('balanced','C2')])
    for key, physical in modes:
        for j, start in enumerate(seeds):
            fit=minimize(lambda v: score(v,key),start,bounds=lat.LIMITS,
                constraints={'type':'ineq','fun':lambda v:margins(v,physical)},
                method='SLSQP',options=dict(maxiter=44,ftol=2.e-7,eps=3.e-6))
            margin=margins(fit.x,physical)
            v=point(tuple(fit.x))
            record=dict(objective=key,physical_model=physical,start=j,solver_status=int(fit.status),
                        iterations=int(fit.nit),message=str(fit.message),min_normalized_margin=margin.min(),
                        margin_vector=margin,candidate_pass=bool(margin.min()>=-2.e-5),
                        score=fit.fun,body_pose=fit.x)
            if v is not None:
                r=pack(fit.x,candidate,v)
                a=v[2]
                e=v[1]
                chart=foot.prepare(DESIGN,e['q'])
                ref,grad=foot.reference(chart,laws)
                stand_chart=foot.prepare(DESIGN,geo.geometry(DESIGN,ankle.STANCE,prior.SC)['q'][0])
                nref,_=foot.reference(stand_chart,laws)
                c2_torque=np.array([laws[l].stiffness*(a[l,1]+ankle.STAND_PITCH[l]-laws[l].rest-(ref[l]-nref[l])) for l in range(2)])
                e_joint=np.concatenate([chart['decode'][l]@(c2_torque[l]*grad[l]) for l in range(2)])
                r.update(C2_spring_Nm=c2_torque,C2_reference_gradient=grad,C2_ref_end_motor_Nm=e_joint,
                         C2_ref_end_motor_peak_Nm=max(abs(e_joint)),
                         passive_equation_specialization='locked sole pose; one free or elastic constraint per true axis; C2 ref in local body coordinates')
                record['metrics']=r
            tries.append(record)
    return tries


def pareto(records):
    passed=[r for r in records if r['candidate_pass'] and r['physical_model'] is None and r.get('metrics')]
    cost=np.array([[r['metrics']['peak_joint_Nm'],max(abs(r['metrics']['holding_axis_Nm'][1])),
                   abs(r['metrics']['roll_required_Nm']),-r['metrics']['CoP_inset_mm']] for r in passed])
    return [r for i,r in enumerate(passed) if not np.any(np.all(cost<=cost[i]-0.+1e-5,axis=1)&
                                                        np.any(cost<cost[i]-2.e-4,axis=1))]


def swing_checks(v,candidate):
    """Keep body and supporting sole fixed; probe foot lift, fore-aft move and return."""
    spans = ((.010,.010),(.020,.020),(.030,.040),(.04,.06),(.060,.308))
    rows=[]
    for span, travel in spans:
        for direction in (-1,1):
            for i,t in enumerate(np.linspace(0,1,41)):
                # Lift before translating and return to zero height at the other contact location.
                lift=span*np.sin(np.pi*t)**2
                movable = .5-.5*np.cos(np.pi*t)
                piv=PIVOTS.copy()
                piv[0]+=[direction*travel*movable,0.,lift]
                st=state(v,candidate,piv)
                row=dict(height_target_mm=1000*span, travel_target_mm=direction*travel*1000,
                         sample=i,relative_lift_mm=lift*1000,hip_fixed=True,model=candidate.name)
                if st is None:
                    rows.append(dict(row,status='closure'))
                    continue
                g,s,a,axes,m,tau,closed,_=st
                angle=np.rad2deg(a)
                co=(s['cg']-PIVOTS[1])[:2]
                cm=min(.09-abs(co[0]),.05-abs(co[1]))
                angle_ok=np.max(abs(angle[:,2]))<=.05 if candidate.pitch_elastic else True
                if candidate.single_pitch: angle_ok &= np.max(abs(angle[:,0]))<=.05
                elif candidate.pitch_elastic: angle_ok &= np.max(abs(angle[:,0]))<=30.
                status='ok_geometric_and_short_load' if (np.min(g['error'][0,:5])>=-2.e-6 and closed<5.e-5
                        and angle_ok and cm>=.005 and max(abs(tau))<=30.47) else 'constraint_fail'
                rows.append(dict(row,status=status,CoP_inset_mm=1000*cm,peak_joint_Nm=max(abs(tau)),
                                 window_margin_deg=40.-max(abs(np.rad2deg(s['phase']))),
                                 ankle_position_error_mm=1000*closed,geometry_margin=g['error'][0,:5].tolist(),
                                 sole_yaw_max_deg=max(abs(angle[:,2])),Roll_hold_stance_Nm=m[1,0],
                                 Pitch_hold_swing_Nm=m[0,1],Roll_hold_swing_Nm=m[0,0]))
    return rows


def main():
    raw, base, _, _ = baseline()
    cases=phase_c.endpoint_versions()
    _, old24, old22=prior.poses()
    b2=phase_c.read_json(phase_c.STAGE_B/'B2_约束消融与候选评估.json')
    new22=np.asarray(next(x for x in b2['compared'] if x['id']=='N0372')['results_3D']['15kg']['x'])
    seeds=(old24,old22,new22)
    for n,p in zip(cases[:3],seeds):
        n['source_body_pose']=p
    law=base[793]['law']
    if not isinstance(law,tuple):
        law=(law,law)
    opts=(ankle.OPTIONS[0],ankle.OPTIONS[1],ankle.OPTIONS[2],ankle.OPTIONS[3],ankle.OPTIONS[4],ankle.OPTIONS[-1])
    records=[]
    for a in opts:
        these=explore_topology(a,seeds,law)
        records.extend(dict(topology=a.name,**z) for z in these)
        print(a.name,'attempts',len(these),'passed',sum(r['candidate_pass'] for r in these),flush=True)
        dump('D2_优化中间结果.json',records)
    front=pareto(records)
    selected=[]
    for a in opts:
        match=[r for r in front if r['topology']==a.name]
        if not match:
            continue
        seed=min(match,key=lambda r: r['metrics']['peak_joint_Nm'])
        if a.name in ('coincident_pitch_roll_free','offset14_pitch_roll_free','ideal_level'):
            selected.extend(swing_checks(seed['body_pose'],a))
    if selected:
        table('D2_零载脚抬摆与再接地.csv',selected)
    dump('D2_空间脚掌与承载.json',dict(endpoints=cases,sha_source=phase_c.signature(
         phase_c.STAGE_B/'B2_约束消融与候选评估.json'), attempts=records, pareto=front,
         configuration=dict(roll_test_stiffness_Nm_rad=9.,CoP_edge_mm=5.,moment_tolerance_Nm=PASSIVE_TOL,
         continuous_reference_Nm=CAP,short_exploration_Nm=30.47,iterations_per_seed=44,
         anchored_SOLE_neutral='phase C hinge pivots in calibrated standing fixture axes'),
         unloaded_swing_review='ideal leveled sole pose, candidate axis compatibility and balance only; no passive swing return assumed'))


if __name__=='__main__':
    main()
