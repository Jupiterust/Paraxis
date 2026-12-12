"""Build phase-C inputs from reviewed records. Does not invoke CAD or send them."""

import csv
import hashlib

import numpy as np

import paraxis_audit_history as audit
import paraxis_audit_cad as cad_archive
import paraxis_contact_model as m
import paraxis_round5_loads as old
import paraxis_stage_b_geometry as geom
import paraxis_stage_b_interface as exchange
import search_footwheel as k
import search_footwheel_b as b


def planar_view(row,positions):
    d=m.Design('review',row)
    body_pitch, gamma, height=positions
    q=m.orientations(np.deg2rad(np.tile(gamma,(2,1))))
    pts,n,hips,w,a,ok=m.positions(d,q,np.deg2rad(body_pitch),0.)
    assert ok.all()
    shift=[0.,0.,height]
    active,regular=old.lateral.spherical(q)
    assert regular.all()
    legs=[]
    for j,L in enumerate('LR'):
        legs.append(dict(leg=L,O_world_mm=1000*hips[j]+shift,C_D_P_E_W_A_world_mm=1000*pts[j]+shift,
                        output_angles=[dict(phi_deg=np.rad2deg(q[j,t,0]),theta_deg=np.rad2deg(q[j,t,1])) for t in range(2)],
                        active_relative_deg=np.rad2deg(active[j]),wheel_axis_world=n[j],
                        main_thin_contact_mm=1000*w[j]+shift,aux_point_contact_mm=1000*a[j]+shift))
    return dict(body_pitch_deg=body_pitch,body_origin_height_mm=height,legs=legs)


def witness(candidate):
    row=np.asarray(candidate['row'])
    main=dict(id=candidate['id'],geometric_note='historical sample, local concept risk witness',
              parameters_mm={key:candidate['screening'][key] for key in
                    ('OC_mm','OD_mm','CP_mm','PE_mm','CE_mm','DP_mm','wheel_diameter_mm','cp_ce','wheel_ratio')},
              auxiliary_radius_mm=row[11],auxiliary_along_CE_mm=row[10],auxiliary_normal_cross_tangent_mm=row[12],
              declared_track_mm=400.,wheel_pref_check_main_DP=True,
              baseline_mass_models=candidate['results_3D'],geometry_source=candidate['source'])
    snapshots=dict(standing=planar_view(row,(0.,row[2:4],800.)),
                   wheel_endpoint=planar_view(row,(row[9],row[13:15],row[7])))
    t=np.linspace(0.,1.,161)
    blend=t*t*(3.-2.*t)
    q=row[2:4]+blend[:,None]*(row[13:15]-row[2:4])
    paras=np.tile(row[:13],(len(t),1))
    p,valid=k.forward(paras[:,:10],q)
    ev=b.evaluate(paras,p,blend*row[9])
    clearance=audit.clearance(paras,p,blend*row[9],ev)[:,audit.NAMES.index('mainwheel_DP')]
    f=int(np.argmin(np.where(valid,clearance,np.inf)))
    snapshots['deepest_DP_projection']=dict(**planar_view(row,(blend[f]*row[9],q[f],ev['H'][f])),
                normalized_historical_path_s=t[f],planar_proxy_clearance_mm=clearance[f])
    solved=candidate['results_3D']['15kg']
    if solved['status']=='end_ideal':
        d=m.Design(candidate['id'],row)
        pose=geom.geometry(d,solved['x'],geom.mass_scenario(d,True),mark_only=True)
        snapshots['single_foot_ideal_15kg']=dict(body_pose_benchmark=solved['x'],
              R_world_from_body=pose['world_R'][0], O_world_mm=1000*pose['hip'][0],C_D_P_E_W_A_world_mm=1000*pose['points'][0],
              wheel_axis_world=pose['norm'][0],phi_deg=np.rad2deg(pose['q'][0,...,0]),
              theta_deg=np.rad2deg(pose['q'][0,...,1]),active_relative_deg=np.rad2deg(pose['N'][0]),
              scope='fixed-foot ideal endpoint, real ankle and continuous support unverified')
    main['representative_positions']=snapshots
    return main


def stage_witnesses():
    name='B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv'
    record=cad_archive.read(exchange.OUT/name)
    saved=cad_archive.read(cad_archive.NATIVE/'P1_离线轨迹下部包络.csv')
    archived=[d for d in saved if d['source_csv']=='394mm_C2_quintic_width_1.25_联合逐帧.csv']
    assert len(archived)==len(record)==1090
    chosen=[
        ('first_left_main_zero_load',next(i for i,x in enumerate(record) if x['L_mode']=='EW' and abs(float(x['LW_Fz_N']))<1e-8)),
        ('left_main_29N_handover',next(i for i,x in enumerate(record) if x['stage']=='approach' and float(x['LW_Fz_N'])>=29.43-1e-8)),
        ('first_left_aux_support',next(i for i,x in enumerate(record) if 'A' in x['L_mode'] and float(x['LA_Fz_N'])>1e-8)),
        ('peak_joint_quasistatic',max(range(len(record)),key=lambda i:max(abs(float(record[i][f'M{k}_Nm'])) for k in range(1,9)))),
        ('most_simultaneous_archived_envelope_marks',max(range(len(record)),key=lambda i:len(archived[i]['collisions'].split(',')))),
        ('four_wheel_end',len(record)-1)
    ]
    series=[]
    for reason,i in chosen:
        r=record[i]
        headings=[np.array([float(r[f'q_{j}1']),float(r[f'q_{j}2'])]) for j in 'LR']
        h=float(r['height_mm'])
        p=float(r['pitch_deg'])
        legs=[]
        for j,name1 in enumerate('LR'):
            assert max(abs(float(r[f'theta_{name1}{k}_deg'])-90) for k in (1,2))<1.e-8
            leg=planar_view(geom.BASE.row,(p,headings[j],h))['legs'][j]
            leg['contact_mode']=r[name1+'_mode']
            leg['foot_pitch_world_deg']=float(r[name1+'_foot_world_deg'])
            leg['foot_lowest_height_mm']=float(r[name1+'_clearance_mm'])
            leg['normal_by_contact_N']={c:float(r[name1+c+'_Fz_N']) for c in 'EWA'}
            legs.append(leg)
        series.append(dict(reference=reason,sample=i,pitch_deg=p,height_mm=h,legs=legs,
                           archived_broad_phase_collision_candidates=archived[i]['collisions'].split(','),
                           expected_use='analytical reference pose for selected native Boolean checks'))
    return series


def main():
    result=exchange.read(exchange.OUT/'B2_约束消融与候选评估.json')
    ask={'N0372','H4008','H2624','H1851'}
    baseline=exchange.read(exchange.OUT/'B1_Paraxis姿态接口_v2.json')
    w=baseline['wheel_and_links']
    native_requests=dict(
        cad_adapter_schema=exchange.VERSION, geometry_change_authority=None,
        preserve_geometry=dict(candidate='N0372',link_lengths_mm=w['candidate_link_lengths_mm'],
             CPE_is_single_rigid_collinear_link=True,main_wheel_ratio=w['main_CE_ratio'],centered_main_hub=True,
             main_wheel_radius_mm=w['main_radius_mm'],aux_radius_mm=w['aux_radius_mm'],
             aux_offset_mm=w['aux_signed_c_forward_and_n_cross_forward_mm'],track_O_mm=w['center_track_mm']),
        proposed_concept_reporting_tolerance=dict(closed_centers_mm=.05,unit_axis_agreement_deg=.05,
               ground_height_residual_mm=.10,old_pose_repeatability_mm=.05,
               classify_positive_boolean_volume_mm3=1.e-6,
               desired_reported_mechanical_gap_mm=.50,
               gap_meaning='research target subject to manufacturing stackup, not a product spec'),
        must_return=dict(assembly=['source working copy hash','study snapshot path','native and analytical method flags','failed shape'],
                 shape=['axial extents','face geometry','min gaps','Boolean volume','actual main and auxiliary tread profile'],
                 kinematics=['O,C,D,P,E,W,A','both ankle axis points and axes','wheel spin axes and axle support sides',
                     'same hand / mirrored physical mapping','encoder and stops if evidenced or null'],
                 load=['contact effective sole polygon','heel load branch and strength assumptions','force application coordinates',
                     'material and measured / budget / placeholder mass categories','CoM and inertia frame','support topology']),
        named_benchmark_wrenches=dict(left_main_touch_normal_N=0.,after_touch_reference_N=29.43,weight_15kg_N=147.15,
                     actual_end_CoP_edge_target_mm=5.,retain_terminal_min_caster_normal_N=10.,
                     rated_joint_continuous_Nm=11.16,model_exploration_transient_cap_Nm=30.47,
                     research_wrench_not_lab_authorization=True),
        ghost_overlap_vs_new_boolean_must_be_separated=True)
    exchange.write('B5_第二轮实体任务输入_v2.json',dict(schema='paraxis.cad-study-brief/2.0',
           state='draft_for_review_unassigned',requests=native_requests,original_poses=baseline['poses'],
           representative_candidates=[witness(c) for c in result['compared'] if c['id'] in ask],
           candidate_C2_contact_and_collision_frames=stage_witnesses(),
           common_frame=baseline['conventions']))
    with (audit.OUT/'本阶段只读源文件指纹.csv').open(encoding='utf-8-sig',newline='') as file:
        reader=csv.DictReader(file)
        root=old.OUT.parent.parent
        check=[]
        for old_hash in reader:
            p=root/old_hash['file']
            h=hashlib.sha256(p.read_bytes()).hexdigest()
            check.append(dict(path=str(p.relative_to(root)),match=h==old_hash['sha256']))
    assert all(x['match'] for x in check)
    exchange.write('B5_历史文件完整性复核.json',dict(checked=len(check),all_match=True,files=check))
    print('phase-B handoff files created, history checked:',len(check))


if __name__=='__main__':
    main()
