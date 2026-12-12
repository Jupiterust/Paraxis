"""Targeted cross-checks of Phase D ankle candidates on load transfer."""

import numpy as np
from scipy.optimize import linprog

import paraxis_round4_joint as joint
import paraxis_round4_support as supp
import paraxis_stage_b_ankle as ankle
import paraxis_stage_b_geometry as geo
import paraxis_stage_c_review as phase_c
import paraxis_staged_foot as foot
from paraxis_stage_d_ankle import PIVOTS, PASSIVE_TOL, state
from paraxis_stage_d_common import CAP, DESIGN, OUT, baseline, dump, table


def model(pose, top, law, reference, start, limit, terminal):
    data=state(pose,top)
    if data is None:
        return None,'leg_closure',None
    g,st,a,axis,_,_,closed,_=data
    if g['error'][0,:5].min()<-2.e-6 or closed>5.e-5:
        return None,'angle_or_leg_geometry',None
    if top.pitch_elastic and (np.max(abs(np.rad2deg(a[:,2])))>.0502 or np.max(abs(np.rad2deg(a[:,0])))>30.):
        return None,'ankle_axis_compatibility',None
    base=supp.support(dict(st,feet=PIVOTS),ankle.SC,level=limit,normal=(0.,None) if terminal else (None,None),
                      mu=.50,edge=.005,want=None,matrix=True)
    # Rigid attachment reference gives the original virtual work. Translate the
    # ground wrench from the sole datum and restore the foot mass offset once.
    torques=base['g_motor'].copy()
    for j in range(2):
        f=base['force'][j,0]
        shift=PIVOTS[j]-st['xyz'][j,3]
        base['m_motor'][4*j:4*j+4]+=st['dec'][j]@st['AA'][j].T@np.cross(shift,np.eye(3)).T@f
        load=np.cross(PIVOTS[j]+ankle.FOOT_CG-st['xyz'][j,3], ankle.WEIGHT)
        torques[4*j:4*j+4]+=st['dec'][j]@st['AA'][j].T@load
    spring,internal,axis_matrix,expected=[],np.zeros(8),[],[]
    if top.pitch_elastic:
        chart=foot.prepare(DESIGN,st['q'])
        r,jr=foot.reference(chart,law)
        _,orig,_=ankle.axes_and_offset(a,top)
        for j in range(2):
            cfg=law[j]
            if reference=='C2':
                pitch=-cfg.stiffness*(a[j,1]+ankle.STAND_PITCH[j]-cfg.rest-(r[j]-start[j]))
                internal[4*j:4*j+4]=chart['decode'][j]@(-pitch*jr[j])
            else:
                pitch=ankle.spring_moment(top,a[j],axis[j],j)[1]
            demand=[-top.k_roll*a[j,0],pitch]
            spring.append(demand)
            for k in (0,1):
                row=axis[j,k]@(base['ankle'][j]-np.cross(orig[j,k],np.eye(3)).T@base['force'][j,0])
                m=axis[j,k]@np.cross(ankle.FOOT_CG-orig[j,k],ankle.WEIGHT)
                axis_matrix.append(row)
                expected.append(demand[k]-m)
    torques+=internal
    base['g_motor']=torques
    obj=np.zeros(len(base['bounds']))
    obj[-1]=1.
    base['ub'][-16:]=np.vstack((-base['m_motor']-obj,base['m_motor']-obj))
    base['u'][-16:]=np.r_[torques,-torques]
    if axis_matrix:
        mat=np.array(axis_matrix)
        base['ub']=np.vstack((base['ub'],mat,-mat))
        base['u']=np.r_[base['u'],np.array(expected)+PASSIVE_TOL,-np.array(expected)+PASSIVE_TOL]
    return base,'assembled',dict(C2_reference_peak_Nm=max(abs(internal)),body_pose=pose.tolist(),
                                  ankle_angles_deg=np.rad2deg(a).tolist(),passive_demands_Nm=spring)


def test_path(label, goal, top, law, reference, rest):
    series=[]
    models=[]
    num=81
    for i,u in enumerate(np.linspace(0.,1.,num)):
        p=ankle.STANCE+u*(np.asarray(goal)-ankle.STANCE)
        m,status,meta=model(p,top,law,reference,rest,'Short',i==num-1)
        row=dict(path=label,topology=top.name,reference=reference,step=i,status=status,body_pose=p.tolist())
        if m is not None:
            models.append(m)
            goal_fn=np.r_[np.zeros(len(m['bounds'])-1),1.]
            opt=linprog(goal_fn,A_eq=m['eq'],b_eq=m['b'],A_ub=m['ub'],b_ub=m['u'],bounds=m['bounds'],method='highs')
            row.update(meta)
            row.update(status='force_pass' if opt.success else 'force_fail',solver_status=opt.status)
            if opt.success:
                tau=-(m['m_motor']@opt.x+m['g_motor'])
                nf=m['force'][:,:,2]@opt.x
                row.update(peak_Nm=max(abs(tau)),left_sole_N=nf[0,0],right_sole_N=nf[1,0],
                           **{f'M{j+1}_Nm':v for j,v in enumerate(tau)})
        series.append(row)
    nc=sum(r['status']=='force_pass' for r in series)
    coupled=False
    if nc==num:
        v, offsets=joint.couple(models,2.5,2.5)
        coupled=v.success
        if coupled:
            for i,(m,row) in enumerate(zip(models,series)):
                x=v.x[offsets[i]:offsets[i+1]]
                tau=-(m['m_motor']@x+m['g_motor'])
                row['coupled_peak_Nm']=max(abs(tau))
    return dict(path=label,frames=num,assembled=len(models),short_static_pass=nc,
                short_load_continuity_pass=coupled,terminal=series[-1]),series


def main():
    result=phase_c.read_json(OUT/'D2_空间脚掌与承载.json')
    raw,base,_,_=baseline()
    law=base[793]['law']
    if not isinstance(law,tuple):
        law=(law,law)
    neutral=geo.geometry(DESIGN,ankle.STANCE,ankle.SC)['q'][0]
    ref,_=foot.reference(foot.prepare(DESIGN,neutral),law)
    ideal=ankle.OPTIONS[-1]
    available={a.name:a for a in ankle.OPTIONS}
    tests=[]
    for item in result['endpoints'][:3]:
        tests.append((item['version'],item['source_body_pose'],ideal, 'ideal'))
    for top,ref_name in [('coincident_pitch_roll_free','C2'),('offset14_pitch_roll_free','CE'),
                         ('coincident_pitch_roll_elastic','CE'),('offset14_pitch_roll_elastic','C2')]:
        available_tries=[v for v in result['attempts'] if v['topology']==top and v['physical_model']==ref_name]
        best=max(available_tries,key=lambda v: v['min_normalized_margin'])
        tests.append((f'{top}_{ref_name}',best['body_pose'],available[top],ref_name))
    trace, results = [], []
    for label,pose,top,ref_name in tests:
        summary,rows=test_path(label, pose, top, law, ref_name, ref)
        trace.extend(rows)
        results.append(summary)
        print(label,summary['assembled'],summary['short_static_pass'],summary['short_load_continuity_pass'],flush=True)
    table('D2_双足到单足联合复算逐帧.csv',trace)
    dump('D2_双足到单足联合复核.json',dict(points_per_case=81,cases=results,torque_reference_Nm=CAP,
         short_exploratory_cap_Nm=30.47,force_continuity_sample_N=2.5,no_actual_timing=True))


if __name__=='__main__':
    main()
