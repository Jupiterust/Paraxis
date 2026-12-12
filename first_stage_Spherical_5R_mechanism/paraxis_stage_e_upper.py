"""Upper closure, coupled angle windows, and the archived D13 identity audit."""

import numpy as np

from screen_four_angles import kinematics
import paraxis_stage_d_common as d
import paraxis_stage_d_paths as trial
from paraxis_stage_e_common import OUT, STAGE_D, read_json, read_table, signature, write_json, write_table


GROUPS = [(60.,50.,-70.),(65.,45.,65.)]


def upper():
    nodes=[]
    slices=[]
    results=[]
    formula_error=0.
    for group,(a,b,origin) in enumerate(GROUPS,1):
        mid=kinematics([a]*2,[b]*2,np.array([90.]),0.)[1][:,0]
        theta=np.arange(75.,105.001,.25)
        _,az,gain=kinematics([a]*2,[b]*2,theta,0.)
        def inverse(t,phi):
            return kinematics([a]*2,[b]*2,np.array([float(t)]),float(phi))[1][:,0]-mid
        for t in (75.,80.,85.,90.,95.,100.,105.):
            err=max(abs(inverse(t,63.)-inverse(t,-27.)-90.))
            formula_error=max(formula_error,float(err))
        offsets=az.T-mid
        mt=np.stack((np.ones_like(gain.T),gain.T),axis=-1)
        sv=np.linalg.svd(mt,compute_uv=False)
        for i,t in enumerate(theta):
            det=np.linalg.det(mt[i])
            nodes.append(dict(group=f'G{group}',theta_deg=t,alpha_deg=a,beta_deg=b,phi_reference_deg=origin,
                offset_J1_deg=offsets[i,0],offset_J5_deg=offsets[i,1],daJ1_dphi=1.,daJ5_dphi=1.,
                daJ1_dtheta=mt[i,0,1],daJ5_dtheta=mt[i,1,1],det=det,
                drive_rate_sigma_max=sv[i,0],drive_rate_sigma_min=sv[i,1],inverse_sigma_max=1/sv[i,1],
                inverse_sigma_min=1/sv[i,0],condition_number=sv[i,0]/sv[i,1]))
            for W in (40.,45.,50.,60.):
                lo=max(-W-offsets[i])+origin
                hi=min(W-offsets[i])+origin
                slices.append(dict(group=f'G{group}',theta_deg=t,active_half_window_deg=W,
                   phi_min_deg=lo,phi_max_deg=hi,span_deg=hi-lo,
                   limiting_low_motor=('J1','J5')[int(np.argmax(-W-offsets[i]))],
                   limiting_high_motor=('J1','J5')[int(np.argmin(W-offsets[i]))]))
        for tband in (5.,10.,15.):
            select=abs(theta-90.)<=tband
            results.append(dict(group=f'G{group}',theta_half_deg=tband,
               ideal_branch_theta_deg=[180-a-b,a+b],J_min_singular_value=float(sv[select,1].min()),
               J_max_singular_value=float(sv[select,0].max()),
               maximum_inverse_gain=float((1/sv[select,1]).max()),
               max_condition_number=float((sv[select,0]/sv[select,1]).max()),
               maximum_per_actuator_theta_gain=float(abs(gain[:,select]).max())))
        # Check analytic speed at the same output phase using finite differences.
        for t in (75.,85.,90.,95.,105.):
            approx=(inverse(t+1.e-4,7.)-inverse(t-1.e-4,7.))/2.e-4
            declared=kinematics([a]*2,[b]*2,np.array([t]),0.)[2][:,0]
            assert max(abs(approx-declared))<2.e-8
    assert formula_error<5.e-12
    write_table('E1_球面闭环雅可比.csv',nodes)
    write_table('E1_θϕ耦合截面.csv',slices)
    write_json('E1_球面上部汇总.json',
       dict(groups=GROUPS,theta_samples_deg=[75,105,.25],active_windows_deg=[40,45,50,60],
            common_drive_invariance_error_deg=formula_error,metrics=results,hardware=dict(hard=None,controller=None,zero=None)))


def audit_d13():
    src=STAGE_D/'D1_复规划与角窗.json'
    original=STAGE_D/'D1_方案13_逐帧.csv'
    index=read_json(src)
    official=next(x for x in index['evaluated'] if x['id']=='D1_方案13')
    matching=[]
    for k in ('02','03'):
        f=STAGE_D/f'D1_方案{k}_逐帧.csv'
        if signature(f)==signature(original):
            matching.append(f.name)
    assert matching and official['status']=='contact_geometry'
    _,base,sole,cx=d.baseline()
    family=trial.Family(base)
    world,height,shift,valid=family.geometry(official['parameters_mm'])
    pitch=family.pitch_schedule(world,official['requested_window'],official['pitch_fraction'])
    if official['seam_lock']:
        pitch=trial.follow_seams(family,base,world,pitch,cx)
    drive=np.repeat((world-pitch[:,None,None]-trial.PHASE).reshape(-1,4),2,axis=1)
    assert abs(abs(drive).max()-official['angle_peak_deg'])<1.e-7
    rows=[]
    for i,(h,p,s,passed,q) in enumerate(zip(height,pitch,shift,valid,drive)):
        r=dict(step=i,stage=base[i]['tag'],height_mm=h*1000.,pitch_deg=p,body_x_mm=(family.world_x[i]+s)*1000.,
               L_mode=base[i]['mode'][0],R_mode=base[i]['mode'][1],leg_IK_regular=bool(passed),
               classification='geometry_only_case_failed',rejecting_contact_geometry_sample=i==official['failed_step'])
        r.update({f'M{j+1}_relative_deg':value for j,value in enumerate(q)})
        rows.append(r)
    assert len(rows)==1090 and rows[159]['height_mm']==389.
    corrected='阶段D_方案13_索引修正_未通过几何逐帧.csv'
    write_table(corrected,rows)
    write_json('阶段D_方案13_索引勘误.json',dict(phase_D_json=str(src),original_trace=str(original),
            original_trace_sha256=signature(original),identical_trace_filenames=matching,
            details='obsolete numeric filename maps byte-for-byte to baseline (02/03), current JSON id=13 has different input trajectory',
            current_json_entry=official,corrected_geometry_trace=corrected,
            force_replay_exists=False,old_files_preserved=True))


if __name__=='__main__':
    upper()
    audit_d13()
