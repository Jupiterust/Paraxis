"""Comparable bounded search for spatial ankle and one-foot postures."""

from functools import lru_cache
import argparse

import numpy as np
from scipy.optimize import linprog, minimize

import paraxis_round4_joint as joint
import paraxis_round4_lateral as lat
import paraxis_round4_support as support
import paraxis_stage_b_ankle as ankle
import paraxis_stage_d_ankle as prev
import paraxis_stage_d_common as d
import paraxis_staged_foot as foot
from paraxis_stage_e_common import CAP, DESIGN, OUT, STAGE_D, read_json, write_json, write_table


TOPOLOGIES = {
    'ideal': (ankle.OPTIONS[-1], None),
    'common_free_CE': (ankle.OPTIONS[1], 'CE'),
    'offset14_elastic_CE': (ankle.OPTIONS[4], 'CE'),
    'common_free_C2': (ankle.OPTIONS[1], 'C2'),
}
GRID = ((40,5),(45,5),(50,5),(40,10),(50,10))
MAX_ITER = 34
SHORT = 30.47


def contact_model(kind, stiffness_reference, laws, projected, p):
    g, st, a, ax, mom, torque, closure, world = p
    rhs = np.zeros((2,2))
    internal = np.zeros(8)
    if stiffness_reference == 'CE':
        rhs = np.stack([ankle.spring_moment(kind,a[j],ax[j],j)[:2] for j in range(2)])
    elif stiffness_reference == 'C2':
        chart=foot.prepare(DESIGN,st['q'])
        r, jac=foot.reference(chart,laws)
        for j,cfg in enumerate(laws):
            delta = a[j,1]+ankle.STAND_PITCH[j]-cfg.rest-(r[j]-projected[j])
            rhs[j] = [-kind.k_roll*a[j,0], -cfg.stiffness*delta]
            internal[4*j:4*j+4]=chart['decode'][j]@(-rhs[j,1]*jac[j])
    return rhs, internal


def geometry_constraints(p, kind, window, tilt):
    g, st, a, ax, mom, torque, closure, w = p
    cop=st['cg'][:2]-prev.PIVOTS[1,:2]
    angular=np.rad2deg(a)
    fit = (np.array([30.,.05])-abs(angular[:,[0,2]]))/10 if kind.pitch_elastic else np.ones((2,2))
    return np.r_[np.deg2rad(tilt)-abs(st['q'][:,:,1]-np.pi/2).max(),
                 np.deg2rad(window)-abs(st['phase']).max(),
                 g['error'][0,2:5],fit.ravel()/5,
                 .085-abs(cop[0]),.045-abs(cop[1]),.00005-closure]


def run_section(name,window,tilt,seeds,laws,neutral):
    kind, passive=TOPOLOGIES[name]
    @lru_cache(maxsize=16)
    def point(key):
        p=prev.state(np.array(key),kind)
        if p is None:
            return None
        return p, *contact_model(kind,passive,laws,neutral,p)

    def constraints(x):
        u=point(tuple(x))
        size=13 if passive is None else 17
        if u is None:
            return np.full(size,-1.)
        p,rhs,internal=u
        margins=geometry_constraints(p,kind,window,tilt)
        val=np.r_[margins,(SHORT-max(abs(p[5]-internal)))/100]
        if passive:
            val=np.r_[val,(prev.PASSIVE_TOL-abs(p[4][:,:2]-rhs)).ravel()/20]
        assert len(val)==size
        return val

    def objective(x,profile):
        u=point(tuple(x))
        if u is None:
            return 1e4
        p,rhs,internal=u
        raw=abs(p[5]-internal).max()
        if profile=='motor':
            return raw
        co=p[1]['cg'][:2]-prev.PIVOTS[1,:2]
        inset=min(.09-abs(co[0]),.05-abs(co[1]))
        return raw+.35*abs(p[4][1]).max()+.20*abs(internal).max()-65*inset

    outcomes=[]
    # Apply the same starts and iteration limit to all selected windows.
    for profile in ('motor','balanced'):
        for i,seed in enumerate(seeds):
            opt=minimize(objective,seed,args=(profile,),method='SLSQP',bounds=lat.LIMITS,
                         constraints={'type':'ineq','fun':constraints},
                         options=dict(maxiter=MAX_ITER,eps=3.e-6,ftol=2.e-8))
            for label, pose in [('starting',np.asarray(seed)),('optimized',opt.x)]:
                u=point(tuple(pose))
                bound=constraints(pose)
                pos=dict(topology=name,active_window_deg=window,theta_half_window_deg=tilt,initial=i,objective=profile,
                         status=str(opt.message),niter=int(opt.nit),pose=pose,attempt_type=label,
                         minimum_solver_constraint=float(bound.min()),constraint_vector=bound,
                         passed=bool(bound.min()>=-1.e-6))
                if u:
                    p,rhs,internal=u
                    record=prev.pack(pose,kind,p)
                    effective=p[5]-internal
                    record.update(peak_joint_with_reference_Nm=max(abs(effective)),torque_with_reference_Nm=effective,
                                  passive_residual_Nm=abs(p[4][:,:2]-rhs),axis_demand_Nm=rhs,
                                  C2_reference_motor_Nm=internal,active_relative_deg=np.rad2deg(p[1]['phase']),
                                  angles_phi_theta_deg=np.rad2deg(p[1]['q']),
                                  passive_mode=passive)
                    pos['metrics']=record
                outcomes.append(pos)
    return outcomes


def local_transfer(selection,laws,neutral):
    kind,law=TOPOLOGIES[selection['topology']]
    target=np.asarray(selection['pose'])
    active_window=selection['active_window_deg']
    tilt=selection['theta_half_window_deg']
    frames=[]
    matrices=[]
    for i,u in enumerate(np.linspace(0.,1.,81)):
        pose=(1-u)*ankle.STANCE+u*target
        p=prev.state(pose,kind)
        row=dict(step=i,topology=selection['topology'],active_window_deg=active_window,
                 theta_half_window_deg=tilt,body_pose=pose.tolist())
        if p is None:
            frames.append(dict(row,status='closure'))
            continue
        row.update(active_relative_deg=np.rad2deg(p[1]['phase']).tolist(),
                   phi_theta_deg=np.rad2deg(p[1]['q']).tolist())
        g=geometry_constraints(p,kind,active_window,tilt)[:9]
        if min(g)<-1.e-6:
            frames.append(dict(row,status='angle_or_ankle_geometry',minimum_geometry_residual=float(min(g))))
            continue
        mat,meta=transfer_matrix(p,kind,law,laws,neutral,i==80)
        cost=np.r_[np.zeros(len(mat['bounds'])-1),1.]
        sol=linprog(cost,A_eq=mat['eq'],b_eq=mat['b'],A_ub=mat['ub'],b_ub=mat['u'],bounds=mat['bounds'],method='highs')
        row.update(meta)
        row.update(status='force_pass' if sol.success else 'force_fail',solver_status=int(sol.status))
        if sol.success:
            row.update(peak_Nm=float(sol.fun),left_normal_N=float(mat['force'][0,0,2]@sol.x),
                       right_normal_N=float(mat['force'][1,0,2]@sol.x))
        frames.append(row)
        matrices.append(mat)
    pointwise=sum(r['status']=='force_pass' for r in frames)
    joint_ok=False
    if pointwise==81:
        fit,offsets=joint.couple(matrices,2.5,2.5)
        joint_ok=bool(fit.success)
        if joint_ok:
            for i,row in enumerate(frames):
                mat=matrices[i]
                v=fit.x[offsets[i]:offsets[i+1]]
                forces=mat['force']@v
                motor=-(mat['m_motor']@v+mat['g_motor'])
                row.update(joint_torques_Nm=motor.tolist(),joint_normals_N=forces[:,0,2].tolist(),
                           coupled_peak_Nm=max(abs(motor)))
    result=dict(topology=selection['topology'],window=active_window,theta_half=tilt,pointwise=pointwise,
                coupled_short_reference=joint_ok,continuous_reference=joint_ok and
                max(r['coupled_peak_Nm'] for r in frames)<=CAP)
    return result,frames


def transfer_matrix(p,kind,reference,laws,neutral,last):
    g,st,a,axis,m,tau,residual,_=p
    base=support.support(dict(st,feet=prev.PIVOTS),ankle.SC,level='Short',
                         normal=(0.,None) if last else (None,None),mu=.50,edge=.005,want=None,matrix=True)
    rhs,internal=contact_model(kind,reference,laws,neutral,p)
    _,orig,_=ankle.axes_and_offset(a,kind)
    motor=base['m_motor']
    gravity=base['g_motor']+internal
    extra, target = [], []
    for j in range(2):
        f=base['force'][j,0]
        shift=prev.PIVOTS[j]-st['xyz'][j,3]
        motor[4*j:4*j+4]+=st['dec'][j]@st['AA'][j].T@np.cross(shift,np.eye(3)).T@f
        M=np.cross(shift+ankle.FOOT_CG,ankle.WEIGHT)
        gravity[4*j:4*j+4]+=st['dec'][j]@st['AA'][j].T@M
        if reference:
            for k in (0,1):
                extra.append(axis[j,k]@(base['ankle'][j]-np.cross(orig[j,k],np.eye(3)).T@f))
                target.append(rhs[j,k]-axis[j,k]@np.cross(ankle.FOOT_CG-orig[j,k],ankle.WEIGHT))
    obj=np.r_[np.zeros(len(base['bounds'])-1),1.]
    base['ub'][-16:]=np.vstack((-motor-obj,motor-obj))
    base['u'][-16:]=np.r_[gravity,-gravity]
    base['g_motor']=gravity
    if extra:
        base['ub']=np.vstack((base['ub'],extra,-np.asarray(extra)))
        base['u']=np.r_[base['u'],np.asarray(target)+prev.PASSIVE_TOL,-np.asarray(target)+prev.PASSIVE_TOL]
    return base,dict(holding_axis_Nm=m.tolist(),C2_motor_reference_Nm=internal.tolist())


def swing(selection):
    kind,ref=TOPOLOGIES[selection['topology']]
    pose=np.asarray(selection['pose'])
    window=selection['active_window_deg']
    tilt=selection['theta_half_window_deg']
    r=[]
    for dist,lift in [(-.02,.020),(.02,.020),(.060,.040),(.308,.060)]:
        for i,t in enumerate(np.linspace(0.,1.,31)):
            piv=prev.PIVOTS.copy()
            dz=lift*np.sin(np.pi*t)**2
            piv[0]+=[dist*(.5-.5*np.cos(np.pi*t)),0.,dz]
            s=prev.state(pose,kind,piv)
            h=dict(topology=selection['topology'],active_window_deg=window,theta_half_window_deg=tilt,
                   travel_target_mm=dist*1000,lift_target_mm=lift*1000,step=i,elevation_mm=dz*1000,body_pose=pose.tolist())
            if s is None:
                r.append(dict(h,status='closure'))
                continue
            margin=geometry_constraints(s,kind,window,tilt)
            # Foot masses and force geometry are recalculated at those points; swing sole is held ideally.
            met=prev.pack(pose,kind,s)
            r.append(dict(h,status='geometry_and_ideal_load' if margin.min()>=-1.e-6 and met['peak_joint_Nm']<=SHORT else 'constraint',
                          min_constraint=margin.min(),active_relative_deg=np.rad2deg(s[1]['phase']).tolist(),
                          phi_theta_deg=np.rad2deg(s[1]['q']).tolist(),
                          predicted_ideal_peak_Nm=met['peak_joint_Nm'],support_CoP_mm=met['CoP_inset_mm'],
                          swing_holding_axes_Nm=s[4][0].tolist()))
    return r


def references():
    _,base,_,_=d.baseline()
    laws=base[793]['law']
    if not isinstance(laws,tuple):
        laws=(laws,laws)
    neutral,_=foot.reference(foot.prepare(DESIGN,ankle.geom.geometry(DESIGN,ankle.STANCE,ankle.SC)['q'][0]),laws)
    return laws,neutral


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--carry',action='store_true')
    args=parser.parse_args()
    if args.carry:
        carry()
        return
    archived=read_json(STAGE_D/'D2_空间脚掌与承载.json')
    seeds=[np.array(v['source_body_pose']) for v in archived['endpoints'][:3]]
    laws,neutral=references()
    summary,tries,frames,sways=[],[],[],[]
    for w,t in GRID:
        for name in TOPOLOGIES:
            if t==10 and name not in ('ideal','common_free_C2'):
                continue
            attempted=run_section(name,w,t,seeds,laws,neutral)
            tries.extend(attempted)
            good=[x for x in attempted if x['passed']]
            selection=min(good,key=lambda x:x['metrics']['peak_joint_with_reference_Nm']) if good else None
            stats=dict(window=w,theta_half=t,topology=name,solves=len(attempted)//2,passing_records=len(good),
                       best=selection, closest_failure=(max(attempted,key=lambda r:r['minimum_solver_constraint']) if not good else None))
            if selection:
                result,series=local_transfer(selection,laws,neutral)
                stats['transfer']=result
                frames+=series
                if t==5:
                    sways+=swing(selection)
            summary.append(stats)
            print(w,t,name, None if not selection else selection['metrics']['peak_joint_with_reference_Nm'],
                  stats.get('transfer'),flush=True)
    write_json('E3_空间脚掌扩窗对照.json',dict(grid=GRID,models=list(TOPOLOGIES),max_iter=MAX_ITER,starts=seeds,
               upper_short_exploration_Nm=SHORT,continuous_reference_Nm=CAP,CoP_edge_mm=5,mu=.50,
               summaries=summary, attempts=tries, archived_endpoint_versions=archived['endpoints'][:3]))
    write_table('E3_单足卸载逐帧.csv',frames)
    write_table('E3_零载脚抬摆逐帧.csv',sways)


def carry():
    """Recheck nested-window comparability without additional optimized starts."""
    source=read_json(OUT/'E3_空间脚掌扩窗对照.json')
    laws,neutral=references()
    output,frames=[],[]
    for rec in source['summaries']:
        w,t,name=rec['window'],rec['theta_half'],rec['topology']
        pool=[l['best'] for l in source['summaries'] if l['topology']==name and l['window']<=w
              and l['theta_half']<=t and l['best']]
        ranked=sorted(pool,key=lambda v:v['metrics']['peak_joint_with_reference_Nm'])
        if not ranked:
            output.append(dict(window=w,theta_half=t,topology=name,carried=0))
            continue
        by_pose={}
        for item in ranked:
            by_pose.setdefault(tuple(np.round(item['pose'],8)),item)
        options=[]
        for j,item in enumerate(by_pose.values()):
            choice=dict(item,active_window_deg=w,theta_half_window_deg=t)
            summary,series=local_transfer(choice,laws,neutral)
            key=f'{name}_w{w}_t{t}_trial{j}'
            for frame in series:
                frame['selection_id']=key
            frames+=series
            options.append(dict(origin_window_deg=item['active_window_deg'],origin_theta_half_deg=item['theta_half_window_deg'],
                          transfer=summary,selection_id=key,endpoint=item,
                          failure_counts={tag:sum(a['status']==tag for a in series) for tag in {a['status'] for a in series}}))
        compatible=[o for o in options if o['transfer']['coupled_short_reference']]
        output.append(dict(window=w,theta_half=t,topology=name,carried=len(options),best_endpoint=options[0],
                           best_short_transfer=(compatible[0] if compatible else None),all=options))
    write_json('E3_嵌套角窗保持与接续.json',output)
    write_table('E3_嵌套接续逐帧.csv',frames)
    check_swing(source,laws,neutral)


def check_swing(source,laws,neutral):
    """Check actual passive moments for the two promising fixed-level probes."""
    tests=[]
    shortlist=[t for t in source['summaries'] if t['topology']=='common_free_C2' and
               t['theta_half']==5 and t['window'] in (45,50) and t['best']]
    for test in shortlist:
        w=test['window']
        goal=test['best']['pose']
        kind,ref=TOPOLOGIES[test['topology']]
        for travel,lift in ((.020,.020),(.060,.040)):
            for j,u in enumerate(np.linspace(0.,1.,31)):
                piv=prev.PIVOTS.copy()
                piv[0]+=[travel*(.5-.5*np.cos(np.pi*u)),0.,lift*np.sin(np.pi*u)**2]
                r=prev.state(goal,kind,piv)
                row=dict(window=w,theta_half=5,trial_forward_mm=travel*1000,trial_lift_mm=lift*1000,step=j)
                if r is None:
                    tests.append(dict(row,status='closure'))
                    continue
                demands,internal=contact_model(kind,ref,laws,neutral,r)
                discrepancy=abs(r[4][:,:2]-demands)
                peak=max(abs(r[5]-internal))
                geom=bool(min(geometry_constraints(r,kind,w,5))>=-1.e-6)
                status='balanced_fixed_level' if geom and discrepancy.max()<=prev.PASSIVE_TOL+2.e-5 and peak<=SHORT else 'failed'
                tests.append(dict(row,status=status,geometry_pass=geom,hold_residual_peak_Nm=discrepancy.max(),
                                 swing_pitch_residual_Nm=discrepancy[0,1],swing_roll_residual_Nm=discrepancy[0,0],
                                 stance_pitch_residual_Nm=discrepancy[1,1],stance_roll_residual_Nm=discrepancy[1,0],
                                 motor_peak_Nm=peak))
    write_table('E3_C2抬摆被动轴逐帧对照.csv',tests)


if __name__=='__main__':
    main()
