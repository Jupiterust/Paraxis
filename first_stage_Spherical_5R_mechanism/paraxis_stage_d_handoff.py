"""Assemble a read-only Phase D engineering evidence pack and digest check."""

from pathlib import Path
import sys
from hashlib import sha256
from zipfile import ZipFile

import numpy as np

import paraxis_stage_c_review as phase_c
from paraxis_stage_d_common import CAP, DESIGN, OUT, baseline, dump, table
from paraxis_stage_d_paths import Family, PHASE, follow_seams


def read(name):
    return phase_c.read_json(OUT/name)


def rows(name):
    return phase_c.read_table(OUT/name)


def pose_row(row):
    f=lambda k: float(row[k])
    pose=dict(step=int(row['step']),height_mm=f('height_mm'),body_pitch_deg=f('pitch_deg'),
              body_x_mm=f('body_x_mm'),stage=row['stage'])
    pose['drive']={f'M{j}':dict(relative_deg=f(f'M{j}_angle_rel_deg'),torque_Nm=f(f'M{j}_Nm')) for j in range(1,9)}
    pose['legs']={}
    for leg,y in zip('LR',(-200.,200.)):
        points={name:[f(f'{leg}_{name}_world_{axis}_mm') for axis in 'xyz'] for name in 'CDPEWA'}
        points['O']=[pose['body_x_mm'],y,pose['height_mm']]
        pose['legs'][leg]=dict(positions_mm=points,geometric_leg_plane_axis=[0.,-1.,0.],
                              outputs=[dict(phi_deg=f(f'q_{leg}{j}'),theta_deg=f(f'theta_{leg}{j}_deg')) for j in (1,2)],
                              fold_angles_deg={k:f(f'{leg}_{k}_deg') for k in ('ODP','OCP','CPD','EPD')},
                              foot_world_pitch_deg=f(f'{leg}_foot_world_deg'),foot_minimum_gap_mm=f(f'{leg}_clearance_mm'),
                              contact_mode=row[f'{leg}_mode'],
                              reactions_N={p:[f(f'{leg}{p}_F{a}_N') for a in 'xyz'] for p in 'EWA'})
    return pose


def source_coverage():
    source=phase_c.OUT/'文件指纹复核.csv'
    prior=phase_c.read_table(source)
    checks=[]
    archive=phase_c.CAD/'阶段C_SolidWorks原生与复核资料.zip'
    with ZipFile(archive) as package:
        entries=set(package.namelist())
        for v in prior:
            filename=Path(v['source'])
            current=phase_c.signature(filename)
            match=current==v['expected_sha256']
            preserved=(sha256(package.read(filename.name)).hexdigest()
                       if not match and v['group']=='phase_c_assembly' and filename.name in entries else None)
            checks.append(dict(group=v['group'],path=v['source'],expected=v['expected_sha256'],
                               current=current,matches=match,archived_alternative=preserved,
                               matching_archive=str(archive) if preserved==v['expected_sha256'] else ''))
    table('阶段D_历史文件保护.csv',checks)
    assert all(v['matches'] or v['matching_archive'] for v in checks), 'historical input has no verified original'
    return dict(total=len(checks),matching_live=sum(v['matches'] for v in checks),
                pinned_to_verified_archive=[Path(v['path']).name for v in checks if not v['matches']])


def export_failures(cases):
    _, path, _, foot_cg=baseline()
    fam=Family(path)
    records=[]
    for item in cases:
        if item['status']=='passed_quasistatic_samples':
            continue
        world,height,dx,regular=fam.geometry(item['parameters_mm'])
        pitch=fam.pitch_schedule(world,item['requested_window'],item['pitch_fraction'])
        if item['seam_lock']:
            pitch=follow_seams(fam,path,world,pitch,foot_cg)
        q=world-pitch[:,None,None]
        relative=np.repeat((q-PHASE).reshape(-1,4),2,axis=1)
        assert abs(abs(relative).max()-item['angle_peak_deg'])<2.e-7
        groups={}
        for i,label in item.get('geometry_failures',[]):
            groups.setdefault(i,[]).append(label)
        if item.get('failed_step') is not None:
            groups.setdefault(item['failed_step'],[]).append('contact_geometry')
        for i in item.get('pointwise_failed',[]):
            groups.setdefault(i,[]).append('pointwise_force')
        for i,(h,p,ok,drive) in enumerate(zip(height,pitch,regular,relative)):
            records.append(dict(path=item['id'],overall_status=item['status'],step=i,case_issues='/'.join(groups.get(i,[])),
                stage=path[i]['tag'],height_mm=h*1000,pitch_deg=p,body_x_mm=(fam.world_x[i]+dx[i])*1000,
                L_mode=path[i]['mode'][0],R_mode=path[i]['mode'][1],ik_regular=bool(ok),
                **{f'M{j+1}_rel_deg':v for j,v in enumerate(drive)}))
    table('D1_未通过方案逐帧几何.csv',records)


def figure(baseline,best):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    def series(raw):
        return np.array([[float(r[f'M{j}_angle_rel_deg']) for j in range(1,9)] for r in raw])
    def max_angle(r):
        return abs(series(r)).max(axis=1)
    curves=rows('D3_弹性胎面连续加载对照.csv')
    fig, ax=plt.subplots(1,2,figsize=(13,4.2),layout='constrained')
    ax[0].plot(max_angle(baseline),label='Archived C2',color='#6b7280',linewidth=2)
    ax[0].plot(max_angle(best),label='Smallest replayed path',color='#087f8c',linewidth=1.3)
    for lim in (35,38,40):
        ax[0].axhline(lim,color='#ba5b32',ls='--',alpha=.6,linewidth=.8)
    for f in (159,793):
        ax[0].axvline(f,color='#58687a',ls=':',alpha=.5)
    ax[0].set(xlabel='Zero-based trajectory sample',ylabel='Max |relative angle| (deg)',ylim=(20,41))
    ax[0].legend(loc='lower left',frameon=False)
    for model,col,descr in (('elastic_treads_rigid_axle','#615f94','Rigid carrier + elastic tread'),
                           ('free','#087f8c','Free roll'),
                           ('linear_0p5','#ad5729','Roll spring 0.5 N m/rad'),
                           ('linear_1p5','#a62d55','Roll spring 1.5 N m/rad')):
        subset=[r for r in curves if r['model']==model and r['step_mm']=='0.0' and
                r['carrier_roll_deg']=='5.0' and r['tread_stiffness_N_mm']=='10.0']
        ax[1].plot([-float(r['hub_height_delta_mm']) for r in subset],
                  [float(r['min_band_N']) for r in subset],color=col,label=descr)
    ax[1].set(xlabel='Local pad approach (mm)',ylabel='Less-loaded band normal force (N)',xlim=(-1.,3.),ylim=(-.25,32))
    ax[1].legend(loc='upper left',frameon=False,fontsize=8)
    for axis in ax:
        axis.grid(alpha=.15)
        axis.spines[['top','right']].set_visible(False)
    fig.savefig(OUT/'阶段D_角窗与辅轮加载.png',dpi=180)
    plt.close(fig)


def main():
    d1=read('D1_复规划与角窗.json')
    more=read('D1_接缝细化.json')
    annex=read('D2_空间脚掌与承载.json')
    transfer=read('D2_双足到单足联合复核.json')
    d3=read('D3_分带与被动Roll汇总.json')
    export_failures(d1['evaluated']+more['trials'])
    candidates=[r for r in d1['evaluated']+more['trials']
                if r['status']=='passed_quasistatic_samples' and r['angle_peak_deg']<=40.+1.e-8]
    best=min(candidates,key=lambda r:(round(r['angle_peak_deg'],8),-r['min_geometric_support_mm'],r['peak_torque_Nm']))
    original=rows('D1_方案02_逐帧.csv')
    final=rows(best['id']+'_逐帧.csv')
    table('D1_最小角窗电机行程.csv',[dict(path=best['id'],**v) for v in best['motor_bounds']])
    assert len(original)==len(final)==1090 and float(final[0]['height_mm'])==800.
    assert abs(float(final[-1]['height_mm'])-450.)<1.e-8
    assert float(final[-1]['L_clearance_mm'])>=39.-1.e-6 and float(final[-1]['R_clearance_mm'])>=39.-1.e-6
    assert best['peak_torque_Nm']<=CAP+1.e-7
    check=[0,158,159,160,348,349,489,490,631,632,633,792,793,794,795,796,1080,1081,1082,1089]
    min_folds={}
    for name,trace in [('archived_replay',original),('best_replay',final)]:
        c=[]
        for leg in 'LR':
            for key in ('ODP','OCP','CPD','EPD'):
                row=min(trace,key=lambda r:float(r[f'{leg}_{key}_deg']))
                c.append(dict(leg=leg,angle=key,step=int(row['step']),degrees=float(row[f'{leg}_{key}_deg'])))
        min_folds[name]=c
    samples=sorted(set(check+[x['step'] for cases in min_folds.values() for x in cases]))
    dump('D4_实体验证输入_v1.json',dict(schema='paraxis.phase-D-mechanical-research/1.0',study_only=True,
          source_cad_basis='Phase C snapshots; no new solid verification',units=dict(dist='mm',angle='deg',force='N',moment='N m'),
          coord_def='math world X forward, Y lateral, Z upward; O and points share one longitudinal origin from first planted contacts',
          limits={k:None for k in ('hard_stop_deg','controller_deg','encoder_zero_deg')},
          mechanics=dict(base='N0372',oc_mm=1000*DESIGN.lengths[0],od_mm=1000*DESIGN.lengths[1],
                         ce_mm=1000*DESIGN.lengths[2],dp_mm=1000*DESIGN.lengths[3],
                         cp_mm=1000*DESIGN.lengths[2]*DESIGN.row[4],track_mm=400.,
                         wheel_radius_mm=1000*DESIGN.radius,caster_radius_mm=1000*DESIGN.aux_radius,
                         caster_axial_bands_mm=[[-20,-12],[12,20]],wheel_center_rule='W=C+s(E-C)',
                         wheel_center_ratio=DESIGN.wheel_ratio,shaft_centres_and_equivalent_axes_preserved=True),
          choices=dict(best_id=best['id'],peak_angle_deg=best['angle_peak_deg'],torque_peak_Nm=best['peak_torque_Nm'],
                       is_sampled_kinematic_and_quasistatic=True,physical_clearance_state='not assessed for these new trajectories',
                       sweep_axial_bound=d3['sweep']),
          joint_motion_bookkeeping=d1['active_motor_order'], minimum_folds=min_folds,
          selected_pose_samples=samples,prior_and_new={n:[pose_row(s[i]) for i in samples]
                                                       for n,s in [('archived_replay',original),('best_replay',final)]},
          foot_endpoints=annex['endpoints'][:3],foot_transfer_rechecks=transfer['cases'],
          evidence_sha256={n:phase_c.signature(OUT/n) for n in ('D1_复规划与角窗.json','D1_接缝细化.json',
                  'D2_空间脚掌与承载.json','D2_双足到单足联合复核.json','D3_分带与被动Roll汇总.json')}))
    figure(original,final)
    count=source_coverage()
    dump('阶段D_验收记录.json',dict(python=sys.version.split()[0],numpy=np.__version__,source_digest_checks=count,
         lower_angle_windows_exist={str(w):any(r['angle_peak_deg']<=w+1.e-8 for r in candidates) for w in (35,38,40)},
         best_fixed_path=best['id'],best_angle_deg=best['angle_peak_deg'],no_CAD_changes=True,
         artifact_inputs_are_archived_and_new_phase_D_results=True))
    print('Best:',best['id'],best['angle_peak_deg'],'geometry packet:',len(samples),'source matches:',count,flush=True)


if __name__=='__main__':
    main()
