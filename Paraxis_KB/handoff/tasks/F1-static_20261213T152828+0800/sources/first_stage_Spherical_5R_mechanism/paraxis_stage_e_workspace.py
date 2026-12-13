"""Turn Phase E trajectories into reviewable workspace and CAD input records."""

from collections import defaultdict
from ast import literal_eval
from json import loads

import numpy as np

import paraxis_stage_d_common as d
import paraxis_staged_foot as foot
from paraxis_stage_e_common import DESIGN, OUT, STAGE_B, STAGE_D, read_json, read_table, signature, write_json, write_table


MOTORS = [f'{s}.{g}.{a}' for s in ('L','R') for g in ('G1','G2') for a in ('J1','J5')]
LEG_LABELS = ('L','R')
POINTS = tuple('CDPEWA')


def planar(source,label,class_name):
    data=read_table(source)
    output=[]
    for i,v in enumerate(data):
        angle=[[float(v[f'q_{leg}{g}']),float(v[f'theta_{leg}{g}_deg'])]
               for leg in LEG_LABELS for g in (1,2)]
        actuators=[float(v[f'M{n}_angle_rel_deg']) for n in range(1,9)]
        if all(f'split_M{n}_Nm' in v and v[f'split_M{n}_Nm'] for n in range(1,9)):
            torque=[float(v[f'split_M{n}_Nm']) for n in range(1,9)]
            key='split_'
        else:
            torque=[float(v[f'M{n}_Nm']) for n in range(1,9)]
            key=''
        loads=[[float(v[f'{key}{leg}{c}_F{a}_N']) for a in 'xyz'] for leg in LEG_LABELS for c in 'EWA']
        output.append(dict(category=class_name,path=label,step=i,stage=v['stage'],height_mm=float(v['height_mm']),
             pitch_deg=float(v['pitch_deg']),modes=[v[f'{s}_mode'] for s in LEG_LABELS],actuators_deg=actuators,
             phi_theta_deg=angle,torques_Nm=torque,forces_E_W_A_L_then_R_N=loads,
             foot_clearance_mm=[float(v[f'{j}_clearance_mm']) for j in LEG_LABELS],
             source_step=int(v.get('source_forward_step') or v['step'])))
    return output


def from_spatial():
    src=read_json(OUT/'E3_嵌套角窗保持与接续.json')
    traces=read_table(OUT/'E3_嵌套接续逐帧.csv')
    maps=defaultdict(list)
    for r in traces:
        maps[r['selection_id']].append(r)
    out=[]
    for item in src:
        named=[]
        for status, field in [('single_ideal_short', 'best_short_transfer'),('unjoined_single_endpoint','best_endpoint')]:
            choice=item.get(field)
            if not choice or choice['selection_id'] in named:
                continue
            named.append(choice['selection_id'])
            selected=maps[choice['selection_id']]
            if status=='unjoined_single_endpoint':
                # Keep failed and approximate geometry as a separate demand hypothesis.
                selected=[r for r in selected if int(r['step'])==80 or r['status']!='force_pass']
            for v in selected:
                if not v.get('active_relative_deg'):
                    continue
                a=lambda key: loads(v[key])
                body=a('body_pose')
                forces=a('joint_normals_N') if v.get('joint_normals_N') else None
                out.append(dict(category=status,path=choice['selection_id'],step=int(v['step']),
                    stage='lateral_unload',height_mm=800.,pitch_deg=np.rad2deg(body[3]),body_pose=body,
                    actuators_deg=a('active_relative_deg'),
                    phi_theta_deg=np.asarray(a('phi_theta_deg')).reshape(4,2).tolist(),
                    torques_Nm=a('joint_torques_Nm') if v.get('joint_torques_Nm') else None,
                    sole_normal_N=forces,point_status=v['status'], ankletopology=item['topology']))
    for v in read_table(OUT/'E3_零载脚抬摆逐帧.csv'):
        if not v.get('active_relative_deg'):
            continue
        body=literal_eval(v['body_pose'])
        i=int(v['step'])
        swing_shift=float(v['travel_target_mm'])*(.5-.5*np.cos(np.pi*i/30))
        out.append(dict(category='unjoined_swing',path=f"{v['topology']}_w{v['active_window_deg']}"
            f"_travel{v['travel_target_mm']}_lift{v['lift_target_mm']}",step=i,stage='local_swing',
              point_status=v['status'],height_mm=800.,pitch_deg=np.rad2deg(body[3]),body_pose=body,
              foot_elevation_mm=float(v['elevation_mm']),swing_foot_forward_mm=swing_shift,
              actuators_deg=literal_eval(v['active_relative_deg']),
              phi_theta_deg=np.asarray(literal_eval(v['phi_theta_deg'])).reshape(4,2).tolist(),
              torques_Nm=None,ankletopology=v['topology']))
    return out


def bounds(rows):
    angles=np.asarray([r['actuators_deg'] for r in rows])
    imin,imax=np.argmin(angles,axis=0),np.argmax(angles,axis=0)
    out=[]
    for j in range(8):
        a,b=angles[imin[j],j],angles[imax[j],j]
        low,high=rows[imin[j]], rows[imax[j]]
        out.append(dict(motor=MOTORS[j],motor_alias=f'M{j+1}',minimum_deg=a,maximum_deg=b,required_travel_deg=b-a,
           demand_midpoint_deg=(a+b)/2,reference_zero_deg=0.,
           suggested_installation_center_relative_deg=(a+b)/2,
           install_reference_assumption='geometric demand centering only; evaluate actual linkage phases/limits and mounting',
           hardware_zero_deg=None,hard_stop_deg=None,controller_limit_deg=None,
           min_path=low['path'],min_step=low['step'],min_stage=low['stage'],
           min_motor_load_Nm=low['torques_Nm'][j] if low.get('torques_Nm') is not None else None,
           max_path=high['path'],max_step=high['step'],max_stage=high['stage'],
           max_motor_load_Nm=high['torques_Nm'][j] if high.get('torques_Nm') is not None else None))
    return out


def transforms_for_planar(row):
    q=np.deg2rad(np.asarray(row['phi_theta_deg']).reshape(2,2,2))
    st=foot.prepare(DESIGN,q,np.deg2rad(row['pitch_deg']))
    assert max(abs(np.rad2deg(st['phi']).ravel()-row['actuators_deg']))<1.e-6
    O=st['hip']+[0.,0.,row['height_mm']/1000]
    points=st['xyz']+[0.,0.,row['height_mm']/1000]
    return st,O,points


def rich_planar(row):
    st,O,points=transforms_for_planar(row)
    packed=dict(row)
    packed.update(point_reference='world axes and ground Z, local body fore-aft origin at O',
                  fold_angles_deg=d.chain_angles(st),O_xyz_mm=1000*O,CDPEWA_xyz_mm=1000*points,
                  leg_plane_normals_world=st['n'])
    return packed


def rich_spatial(row):
    from paraxis_stage_d_ankle import state, PIVOTS
    from paraxis_stage_e_ankle import TOPOLOGIES
    topology=row['ankletopology']
    body=np.asarray(row['body_pose'])
    pivots=PIVOTS.copy()
    if row['category']=='unjoined_swing':
        pivots[0]+=np.array([row['swing_foot_forward_mm'],0.,row['foot_elevation_mm']])/1000
    p=state(body,TOPOLOGIES[topology][0],pivots)
    if p is None:
        return row
    g,s,a,axes,m,_,_,_=p
    assert max(abs(np.rad2deg(s['phase'])-row['actuators_deg']))<1.e-6
    return dict(row,point_reference='world anchored sole geometry',O_xyz_mm=g['hip'][0]*1000,
                CDPEWA_xyz_mm=g['points'][0]*1000,leg_plane_normals_world=g['norm'][0],
                footing_mm=pivots*1000, ankle_axes_world=axes,ankle_angles_deg=np.rad2deg(a),
                external_holding_axis_Nm=m,body_rotation_world_from_local=g['world_R'][0])


def transmission(sampled):
    rows=[]
    verify_max=0.
    for records in sampled:
        for row in records:
            st,O,points=transforms_for_planar(row)
            for i,leg in enumerate(LEG_LABELS):
                B=st['decode'][i].T
                lower=st['j'][i]
                for j,point in ((3,'E'),(4,'W'),(5,'A')):
                    coupled=lower[j]@B
                    sv=np.linalg.svd(coupled,compute_uv=False)
                    lv=np.linalg.svd(lower[j],compute_uv=False)
                    # Independently check finite-difference v=J*da for one leg in a fixed body pose.
                    if row['step']==0 and point=='E':
                        da=np.array([.10,-.03,.08,.06])
                        dq=(B@da).reshape(2,2)
                        eps=2.e-6
                        q=st['q'].copy()
                        q[i]+=eps*dq
                        new_q=foot.prepare(DESIGN,q,st['pitch'])
                        fd=(new_q['xyz'][i,j]-st['xyz'][i,j])/eps
                        verify_max=max(verify_max,np.linalg.norm(fd-coupled@da))
                    rows.append(dict(path=row['path'],stage=row['stage'],step=row['step'],leg=leg,point=point,
                        first_sigma_m_per_rad=sv[0],third_sigma_m_per_rad=sv[-1],
                        lower_first_sigma_m_per_rad=lv[0],lower_third_sigma_m_per_rad=lv[-1],
                        inverse_worst_rad_per_m=(1/sv[-1] if sv[-1]>1.e-9 else None),
                        equal_100N_Fz_motor_peak_Nm=max(abs(coupled.T@[0.,0.,100.])),
                        determinant_output_to_motor=np.linalg.det(np.linalg.inv(B)),
                        loaded_Z_N=row['forces_E_W_A_L_then_R_N'][i*3+j-3][2]))
    assert verify_max<1.e-5
    write_table('E1_上下部耦合逐点雅可比.csv',rows)
    write_json('E1_耦合传力抽样统计.json',dict(point_feedback='E/W/A centre translations at fixed body',
        finite_difference_max_error_m_per_rad=verify_max,
        summaries=[dict(path=name,samples=len(series)//6,point=pt,
                   min_sigma_m_rad=min(x['third_sigma_m_per_rad'] for x in series if x['point']==pt),
                   max_unit100_Nm=max(x['equal_100N_Fz_motor_peak_Nm'] for x in series if x['point']==pt))
                   for name in dict.fromkeys(x['path'] for x in rows)
                   for series in [[x for x in rows if x['path']==name]] for pt in ('E','W','A')]))


def historical():
    p=STAGE_B.parent
    candidates=np.load(p/'全局候选.npy',allow_pickle=False)
    flags=np.load(p/'全局直连路径标记.npy',allow_pickle=False)
    return [dict(assumed_angle_deg=w,pass_archived_planar=int((flags&(candidates[:,15]<=w)).sum()),
          matched_target_height=int((flags&(candidates[:,15]<=w)&(abs(candidates[:,7]-450)<=5)).sum()))
          for w in (40,45,50,60)]


def main():
    paths=[
        (STAGE_B/'B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv','394mm_C2','switch_C2_math'),
        (STAGE_D/'D1_方案05_逐帧.csv','D05','switch_C2_math'),
        (STAGE_D/'D1_方案06_逐帧.csv','D06','switch_C2_math'),
        (OUT/'E2_45_level_0_41_逐帧.csv','E2_horizontal','switch_ideal_sole_math'),
        (OUT/'E2_水平分支准静态逆序.csv','E2_horizontal_reverse','switch_ideal_sole_math'),
    ]
    planar_records=[planar(*args) for args in paths]
    spatial=from_spatial()
    every=[r for section in planar_records for r in section]+spatial
    categories=defaultdict(list)
    for r in every:
        categories[r['category']].append(r)
    env=[]
    grouping=[]
    for name,r in categories.items():
        env.extend(dict(category=name,**b) for b in bounds(r))
        grouping.append(dict(category=name,samples=len(r),paths=len(set(x['path'] for x in r))))
    all_switch=[r for n in ('switch_C2_math','switch_ideal_sole_math') for r in categories[n]]
    # Conditional engineering demand unions remain explicitly labelled.
    env.extend(dict(category='switch_only_union_two_sole_models',**b) for b in bounds(all_switch))
    optional=all_switch + categories.get('single_ideal_short',[])
    env.extend(dict(category='conditional_union_switch_and_short_ideal_single',**b) for b in bounds(optional))
    write_table('E4_八电机角度行程与工况.csv',env)
    sweep=[]
    for row in every:
        for k,(phi,theta) in enumerate(row['phi_theta_deg']):
            sweep.append(dict(category=row['category'],path=row['path'],step=row['step'],stage=row['stage'],
              leg=LEG_LABELS[k//2],group=f'G{k%2+1}',phi_deg=phi,theta_deg=theta,axis_1_deg=row['actuators_deg'][k*2],
              axis_5_deg=row['actuators_deg'][k*2+1],point_status=row.get('point_status','sampled_replay')))
    write_table('E4_两组θϕ真实组合扫掠序列.csv',sweep)
    selected=[]
    sample_paths=[]
    key_steps_by_path={
        '394mm_C2':[0,158,159,160,490,632,793,794,795,1081,1089],
        'D05':[0,159,793,794,795,1089], 'D06':[0,159,793,794,795,1089],
        'E2_horizontal':[0,100,213,214,254,255,295,296,335,336,337,376,377,378,393],
        'E2_horizontal_reverse':[0,16,57,98,139,180,293,393],
    }
    for r in planar_records:
        sel=set(key_steps_by_path[r[0]['path']])
        ang=np.array([x['actuators_deg'] for x in r])
        select=sel|set(np.argmin(ang,axis=0))|set(np.argmax(ang,axis=0))
        selected.extend(rich_planar(r[i]) for i in sorted(select))
        if not r[0]['path'].endswith('_reverse'):
            sample=np.unique(np.r_[np.linspace(0,len(r)-1,61).astype(int),list(select)])
            sample_paths.append([r[i] for i in sample])
    # Representative loaded endpoints and limiting states in archived short-only / failed transfers.
    unique=set()
    for r in spatial:
        if r['category']=='unjoined_swing':
            if r['path']!='common_free_C2_w50_travel60.0_lift40.0' or r['step'] not in (0,15,30):
                continue
        elif r['step'] not in (0,40,80):
            continue
        key=(r['ankletopology'],tuple(np.round(r['body_pose'],8)),r['category'],
             r['step'] if r['category']=='unjoined_swing' else None)
        if key not in unique:
            selected.append(rich_spatial(r))
            unique.add(key)
    transmission(sample_paths)
    hist=historical()
    write_table('E4_历史宽角窗候选统计.csv',hist)
    write_json('E4_E5_关键姿态与扫掠索引_v1.json',dict(schema='paraxis.phase-e.workspace/1.0', study_only=True,
          units=dict(angle='deg',position='mm',force='N',torque='N m'),
          source_archives=[dict(path=str(p),sha256=signature(p),study=tag) for p,tag,k in paths],
          grouping=grouping,limits=dict(encoder_zero=None,control=None,hard=None),
          references=dict(math_G1_phi_deg=-70.,math_G2_phi_deg=65.,CATIA_or_CAD_absolute='map from measured rotations separately'),
          scoped_envelopes=env, trajectory_sweep_csv='E4_两组θϕ真实组合扫掠序列.csv',
          sample_intervals='Consecutive samples of each path only; no independence between the ten active/output coordinates',
          representative_poses=selected,
          installation_note='Angle interval midpoint is a provisional mechanical demand centre, not a redefined encoder zero. No swept housing / complete joint boundary is certified.',
          first_round_archived_candidates=hist))
    print('Workspace:',len(every), 'combined sweep records:',len(sweep),'selected poses:',len(selected),flush=True)


if __name__=='__main__':
    main()
