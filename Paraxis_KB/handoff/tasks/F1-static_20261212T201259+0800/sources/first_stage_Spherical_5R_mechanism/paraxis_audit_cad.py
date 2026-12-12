"""Stage A. Compare archived CAD readback with mathematical source data."""

from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

import paraxis_audit_history as audit
import paraxis_round5_loads as old
import paraxis_contact_model as m

SW=old.OUT.parent/'SolidWorks'
NATIVE=SW/'N0372_原生骨架'
ANKLE=SW/'P2_脚掌概念'
ZIP_OR_TEMP={'temp1','temp2','temp3'}


def load(p):
    return json.loads(p.read_text('utf-8-sig'))


def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def hash_file(p):
    try:
        return hashlib.sha256(p.read_bytes()).hexdigest()
    except OSError:
        return None


def tensor_from_products(raw):
    return np.asarray(raw).reshape(3,3)*(2.*np.eye(3)-1.)


def mass_review(joint,native,readback):
    data=joint['mass_properties']
    mass=np.array([x['mass_kg'] for x in data['parts'].values()])
    transforms=np.array([x['transform_CAD_standing'] for x in data['parts'].values()])
    rotate=transforms[:,:9].reshape(-1,3,3).transpose(0,2,1)
    center=np.array([x['center_mm'] for x in data['parts'].values()])/1000
    world=np.einsum('nij,nj->ni',rotate,center)+transforms[:,9:12]
    total=np.average(world,axis=0,weights=mass)
    d=world-total
    correction=mass[:,None,None]*(np.sum(d*d,axis=1)[:,None,None]*np.eye(3)-d[:,:,None]*d[:,None,:])
    parts_I=np.array([p['inertia_about_com_kg_m2'] for p in data['parts'].values()])
    i=(rotate@parts_I@rotate.transpose(0,2,1)+correction).sum(axis=0)
    original=read(SW/'P0_02_质量惯量.csv')
    max_csv=0.
    raw_error=0.
    checks=[]
    cad_to_math=np.asarray(joint['math_to_cad']).T
    for p in original:
        if p['role'] not in data['parts']:
            continue
        part=data['parts'][p['role']]
        I=parts_I[list(data['parts']).index(p['role'])]
        csv_i=np.array([[float(p[f'I{x}{y}']) for y in 'xyz'] for x in 'xyz'])
        max_csv=max(max_csv,float(np.max(abs(I-csv_i))))
        raw_error=max(raw_error,float(np.max(abs(tensor_from_products(part['solidworks_inertia_api_values_kg_m2'])-I))))
    for a in native['pose_results']:
        own=tensor_from_products(a['inertia_api_raw_kg_m2'])
        target=np.asarray(a['inertia_about_com_world_kg_m2'])
        assert np.max(abs(own-target))<1.e-10
        checks.append(dict(pose=a['pose_id'],mass=a['mass_kg'],mass_sum_of_role_rows=sum(v['mass_kg'] for v in a['part_mass'].values()),
                           local_parts=len(a['part_mass']),smallest_inertia_eigenvalue_kgm2=float(np.linalg.eigvalsh(target).min())))
    raw=readback['assembly_records'][0]
    out=dict(component_count=len(mass),csv_rows=len(original),sum_parts_mass_kg=mass.sum(),CAD_weighted_COM_mm=1000*total,
             CAD_inertia_com_kgm2=i,math_body_COM_mm=1000*cad_to_math@total,math_body_inertia_com_kgm2=cad_to_math@i@cad_to_math.T,
             native_COM_rebuild_error_mm=np.max(abs(1000*total-data['assembly']['center_mm'])),
             native_inertia_rebuild_error_kgm2=np.max(abs(i-data['assembly']['inertia_about_com_kg_m2'])),
             csv_matrix_max_error_kgm2=max_csv,raw_sign_rebuild_max_error_kgm2=raw_error,
             assigned_materials=dict(Counter(str(x['material']) for x in data['parts'].values())),
             cad_four_motor_mass_kg=sum(data['parts'][x]['mass_kg'] for x in ('M1','M2','M3','M4')),
             raw_readback_component_count=len(raw['components']),raw_doc_preexisting=raw['existing_document_in_memory'],
             native_skeleton=checks)
    assert out['native_COM_rebuild_error_mm']<1.e-8 and out['native_inertia_rebuild_error_kgm2']<1.e-12
    return out


def pose_review(exchange,upper,skeleton,native,joint):
    radius=exchange['wheel']['main_radius_mm']
    ar=exchange['wheel']['aux_radius_mm']
    ratio=exchange['wheel']['main_CE_ratio']
    Rmc=np.asarray(joint['math_to_cad'])
    assert np.max(abs(Rmc@Rmc.T-np.eye(3)))<1.e-10 and abs(np.linalg.det(Rmc)-1.)<1.e-10
    records=[]
    for i,a in enumerate(exchange['poses']):
        n=native['pose_results'][i]
        s=skeleton['pose_results'][i]
        assert n['pose_id']==s['pose_id']==a['label']
        angles=np.asarray(a['phi_theta_deg'])
        sw_q=np.asarray(s['theta_phi_deg'])
        slopes=np.asarray(a['leg_plane_normal'])
        o=np.asarray(a['ball_O_mm'])
        points=np.array(a['points_C_D_P_E_W_A_mm'])
        comR=np.asarray(a['body_rotation'])
        raw=(points[:,:2]-o[:,None,:])@comR
        to_cad=raw@Rmc.T
        lens=np.linalg.norm(raw,axis=-1)
        regenerate=np.rad2deg(np.stack((np.arctan2(raw[...,0],-raw[...,2]),np.arccos(raw[...,1]/lens)),axis=-1))
        c,d,p,e,w,ac=np.moveaxis(points,1,0)
        direct_wheel_error=np.linalg.norm(w-c-ratio*(e-c),axis=1)
        patch=np.asarray(a['wheel_contact_mm'])
        ideal_lat_error=np.max(abs(np.sum((patch-w)*slopes,axis=1)))
        ideal_wheel_radius_error=np.max(abs(np.linalg.norm(patch-w,axis=1)-radius))
        foot_to_ground=np.array([n['ground_clearance_mm'][f'{leg}.sole'] for leg in 'LR'])
        native_h=np.array([n['ground_clearance_mm'][f'{leg}.main_wheel'] for leg in 'LR'])
        native_a=np.array([n['ground_clearance_mm'][f'{leg}.aux_wheel'] for leg in 'LR'])
        raw_projection_lead=14*abs(slopes[:,2])
        raw_prediction=patch[:,2]-raw_projection_lead
        a_prediction=ac[:,2]-ar*np.sqrt(1-slopes[:,2]**2)-11*abs(slopes[:,2])
        upper_pair=[x for x in upper['pose_results'] if x['pose_id']==a['label']]
        up_angles=np.array([x['theta_phi_deg'] for x in upper_pair])
        active_upper=np.array([x['active_angles_deg'] for x in upper_pair])
        drive=np.asarray(a['active_relative_deg'])
        math_drive,real_branch=old.lateral.spherical(np.deg2rad(regenerate))
        ref=np.array([[47.139785024802194,11.633210356864959],[0.,0.]])
        assert np.max(abs(drive-active_upper))<1.e-6
        assert real_branch.all() and np.max(abs(np.rad2deg(math_drive)-drive))<1.e-6
        assert np.max(abs(sw_q-angles))<1.e-9 and np.max(abs(up_angles[...,::-1]-angles))<1.e-9
        wrong_angles=sw_q[...,::-1]
        wrong_rays=m.vectors(np.deg2rad(wrong_angles))*lens[...,None]
        updated=np.array(n['active_relative_deg']).reshape(2,2,2)
        target_points=np.array(skeleton['points'][i])
        row=dict(pose=a['label'],P0_angle_order='theta,phi',P1_named_theta_phi_deg_actual_order='phi,theta',
                 verified_P0_pose_angle_max_error_deg=float(np.max(abs(up_angles[...,::-1]-angles))),
                 P1_copied_angle_max_error_deg=float(np.max(abs(sw_q-angles))),
                 wrong_theta_count_outside_85_95=int((abs(sw_q[...,0]-90)>5.000001).sum()),
                 wrong_order_max_rotation_input_delta_deg=float(np.max(abs(wrong_angles-angles))),
                 wrong_order_position_error_mm=float(np.max(np.linalg.norm(wrong_rays-raw,axis=-1))),
                 drive_metadata_delta_deg=float(np.max(abs(updated-drive))),
                 output_rebuilt_active_delta_deg=float(np.max(abs(np.rad2deg(math_drive)-drive))),
                 G1_CAD_ref_deg=(drive+ref)[:,0,:],G2_relative_ref_deg=drive[:,1,:],
                 theta_degrees_extrema=[float(angles[...,1].min()),float(angles[...,1].max())],
                 kinematic_angle_from_world_delta_deg=float(np.max(abs(regenerate-angles))),
                 skeleton_input_point_max_delta_mm=float(np.max(abs(points-target_points))),
                 rotation_determinant=float(np.linalg.det(comR)),
                 CAD_local_OC_OD_rays=to_cad/lens[...,None],
                 W_line_residual_mm=direct_wheel_error, W_contact_plane_error_mm=float(ideal_lat_error),
                 W_ground_radius_error_mm=float(ideal_wheel_radius_error),
                 math_mainwheel_clearance_mm=patch[:,2],native_mainwheel_clearance_mm=native_h,
                 finite_width_main_from_math_normal_mm=raw_prediction,
                 cad_finite_width_main_delta_mm=native_h-raw_prediction,native_auxwheel_clearance_mm=native_a,
                 finite_width_aux_from_math_normal_mm=a_prediction,
                 math_auxwheel_point_clearance_mm=np.asarray(a['caster_contact_mm'])[:,2],
                 native_sole_clearance_mm=foot_to_ground,
                 O_and_CPE_plane_max_error_mm=max(np.max(abs(np.sum((p-c)*slopes,axis=1))),
                      np.max(abs(np.sum((e-c)*slopes,axis=1))),np.max(abs(np.sum((d-o)*slopes,axis=1)))),
                 left_right_nearest_pair_report=n['mesh_comparison']['screen_min']['legs'],
                 absolute_upper_drive_assumption=np.max(abs(drive)))
        records.append(row)
    return records


def collision_review(native,ankle):
    src=read(NATIVE/'P1_实体干涉.csv')
    by_pair=defaultdict(list)
    by_pose=defaultdict(Counter)
    for a in src:
        by_pose[a['pose_id']][a['classification']]+=1
        pair=' / '.join(sorted((a['component_a'],a['component_b'])))
        by_pair[(a['classification'],pair)].append((a['pose_id'],float(a['volume_mm3'])))
    published=[dict(classification=cl,pair=pa,poses=len(v),min_mm3=min(n for _,n in v),max_mm3=max(n for _,n in v),details=v)
               for (cl,pa),v in sorted(by_pair.items())]
    offline=read(NATIVE/'P1_离线轨迹下部包络.csv')
    groups=defaultdict(list)
    for a in offline:
        groups[a['source_csv']].append(a)
    counts={}
    core={}
    feet={}
    for source,data in groups.items():
        source_folder=old.lateral.OUT if source.startswith('397') else old.OUT
        rows=read(source_folder/source)
        field=['height_mm','pitch_deg','q_L1','q_L2','q_R1','q_R2',
               'theta_L1_deg','theta_L2_deg','theta_R1_deg','theta_R2_deg']
        core[source]=np.array([[float(r[f]) for f in field] for r in rows])
        feet[source]=np.array([[float(r[f'{leg}_foot_world_deg']) for leg in 'LR'] for r in rows])
        pairs=Counter(x for r in data for x in r['collisions'].split(',') if x)
        counts[source]=dict(samples=len(data),collision_frames=sum(bool(a['collisions']) for a in data),pairs=pairs,
            interleg_collision_frames=sum(any(x.split('/')[0][:1]!=x.split('/')[1][:1] for x in a['collisions'].split(',') if '/' in x) for a in data))
    variants=list(groups)
    first=variants[0]
    for name in variants[1:]:
        counts[name]['core_max_abs_error_unsigned_mixed_deg_mm_vs_first']=np.max(abs(core[name]-core[first]))
        dg=abs(feet[name]-feet[first])
        counts[name]['sole_pitch_diff_frames_vs_first']=int((np.max(dg,axis=1)>1.e-8).sum())
        counts[name]['sole_pitch_max_diff_deg_vs_first']=np.max(dg)
        counts[name]['collision_pair_list_diff_frames_vs_first']=sum(a['collisions']!=b['collisions']
                                       for a,b in zip(groups[name],groups[first]))
    return dict(by_pose=by_pose,pairs=published,offline=counts,
                stop_boundary=ankle['roll_stop_boundary'])


def ankle_review(ank):
    # Two-axis orientation compatibility is evaluated independently from offsets.
    roll=load(old.OUT/'Roll刚度反求与空间约束.json')
    hist=read(old.OUT/'Roll_Pitch_偏航残差逐帧.csv')
    result={}
    for case,data in ank['A_and_B_math_replay'].items():
        result[case]={}
        matching=[x for x in hist if x['case']==case]
        for leg,replay in data.items():
            a=np.array([[float(x[f'{leg}_{p}_deg']) for p in ('roll','pitch','yaw_residual')] for x in matching])
            q_roll=a[:,0]
            delta=Rotation.from_euler('x',q_roll,degrees=True).apply([0,0,-14.])+[0,0,14.]
            # Decompose the same measured orientations with the opposite axis order.
            with np.errstate(invalid='raise'):
                swapped=Rotation.from_euler('XYZ',a,degrees=True).as_euler('YXZ',degrees=True)
            result[case][leg]=dict(max_roll_offset_mm=np.max(np.linalg.norm(delta,axis=1)),
                per_axis_max_abs_offset_mm=np.max(abs(delta),axis=0),endpoint_offset_mm=delta[-1],
                endpoint_Yaw_deg=a[-1,2],opposite_axis_order_Yaw_max_abs_deg=np.max(abs(swapped[:,2])),
                yaw_frames_above_0p05=int((abs(a[:,2])>.05).sum()),
                difference_vs_SW_report_mm=np.max(np.linalg.norm(delta,axis=1))-replay['max_articulated_pitch_axis_displacement_mm'],
                matches_verified_endpoint=np.max(abs(q_roll))<=6.710205078125)
    result['C']=dict(rank=ank['C_planar_Jacobian_rank'], mobility_after_ties=ank['leg_system_mobility_with_ties'],
                    release=ank['compliant_release_test'])
    result['math_baseline_order']=roll['24Nm']['neutral_basis']
    return result


def snapshot():
    paths=[p for p in SW.rglob('*') if p.is_file() and p.suffix.lower() in ('.md','.csv','.json','.zip')]
    manifest=[]
    for p in sorted(paths):
        relative=p.relative_to(SW)
        primary=[str(x) for x in relative.parts if x not in ZIP_OR_TEMP]
        primary=SW.joinpath(*primary)
        h=hash_file(p)
        manifest.append(dict(file=str(relative),bytes=p.stat().st_size,sha256=h,
              duplicate_parent_same_sha256=hash_file(primary)==h if primary!=p and primary.exists() else None))
    return manifest


def source_hash_manifest():
    b=old.OUT.parent.parent
    groups=(SW,old.OUT,old.lateral.OUT,b/'N0372完整切换')
    records=[]
    for folder in groups:
        for p in sorted(folder.rglob('*')):
            if p.is_file() and not p.name.startswith('~$') and p.suffix.lower() in {
                '.md','.json','.csv','.zip','.gif','.sldasm','.sldprt'
            } and not set(p.relative_to(folder).parts)&ZIP_OR_TEMP:
                records.append(dict(file=str(p.relative_to(b)),size_bytes=p.stat().st_size,sha256=hash_file(p)))
    return records


def main():
    p01=load(SW/'P0_01_原装配只读回读.json')
    j=load(SW/'P0_02_关节安装面与质量.json')
    curves=load(SW/'P0_02_原生圆柱与平面.json')
    axes=read(SW/'P0_02_关节轴线.csv')
    p03=load(SW/'P0_03_上部关节窗口与候选姿态.json')
    dense=read(SW/'P0_03_倾转临界加密.csv')
    coarse=read(SW/'P0_03_关节窗口扫描.csv')
    witness=load(SW/'P0_03_原生实体布尔见证.json')
    p1=load(NATIVE/'P1_实体姿态回读.json')
    p1extra=read(NATIVE/'P1_姿态驱动与净距.csv')
    p2=load(ANKLE/'P2_原生中位回读.json')
    p2extra=read(ANKLE/'P2_局部摆位干涉.csv')
    n=load(NATIVE/'N0372_骨架参数与姿态边界.json')
    geo=load(ANKLE/'P2_运动几何与参数.json')
    exch=load(old.OUT/'第五轮_CAD数学姿态交换.json')
    registry=load(SW/'P0_既有原生证据与坐标对齐.json')
    historic=read(SW/'P0_G1_历史实体θ90方位与主动角.csv')
    assert np.max(abs(np.asarray(registry['registration']['CAD_from_math_body_rotation'])-j['math_to_cad']))<2.e-12
    assert len(coarse)==837 and len(dense)==82 and len(witness)==32 and len(p1extra)==7
    raw_pairs=Counter(tuple(sorted(v['pair'])) for s in witness for v in s['results'] if v['volume_mm3']>1.e-7)
    witness_calls=sum(len(s['results']) for s in witness)
    windows={}
    for g in ('G1','G2'):
        rs=[v for v in dense if v['group']==g]
        small=[v for v in coarse if v['group']==g]
        windows[g]=dict(scan_status=Counter(v['status'] for v in small),
                smallest_mesh_gap_mm=min(float(v['mesh_clearance_mm']) for v in small if v['mesh_clearance_mm']),
                phi_interval_by_theta={str(d):[float(v['phi_min_math_deg']),float(v['phi_max_math_deg'])]
                    for v in rs for d in (float(v['theta_deg']),) if d in (85.,90.,95.)},
                native_flag_rows=sum(v['native_boolean_checked'].lower()=='true' for v in small))
    study=dict(geometry_raw_cylinder_parent_parts=len(curves),joint_axis_csv_rows=len(axes),
               max_axis_residual_mm=max(float(v['O残差_mm']) for v in axes),coarse_count=len(coarse),dense_count=len(dense),
               witness_pose_count=len(witness),witness_pair_calls=witness_calls,positive_witness_pairs={'/'.join(k):v for k,v in raw_pairs.items()},
               historical_G1_samples=len(historic),window=windows,local_ankle_test_rows=len(p2extra),
               archived_source_hash_entries=len(j['sources_and_hashes']),
               archived_source_hash_matches=sum(hash_file(Path(p['path']))==p['sha256'].lower() for p in j['sources_and_hashes']),
               p0_01_hash_match=p01['available_source_hashes_match'])
    poses=pose_review(exch,p03,n,p1,j)
    audit.emit('实体复审_行程坐标接地与质量.json',dict(inventory=study,pose=poses,mass=mass_review(j,p1,p01),
        ankle=ankle_review(geo),interference=collision_review(p1,p2),CoP_22Nm=p1['contact_patch_22Nm']))
    audit.report_csv('实体复审_七姿态_角字段与接地.csv',[
        {k:str(v) if isinstance(v,np.ndarray) else v for k,v in item.items()} for item in poses])
    audit.report_csv('实体复审_输入文件与副本校验.csv',snapshot())
    audit.report_csv('本阶段只读源文件指纹.csv',source_hash_manifest())
    print('CAD audit',study,flush=True)


if __name__=='__main__':
    main()
