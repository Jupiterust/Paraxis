"""Versioned, read-only migration of the seven archived math/CAD poses."""

import csv
import hashlib
import json

import numpy as np

import paraxis_audit_cad as archive
import paraxis_round5_loads as old

OUT=old.OUT.parent.parent/'第五轮_阶段B数学与实体准备'
VERSION='paraxis.pose-exchange/2.0'
CAD_ZERO=np.array([[47.139785024802194,11.633210356864959],[0.,0.]])
PHI0=np.array([-70.,65.])


def read(path):
    return json.loads(path.read_text('utf-8-sig'))


def write(name,value):
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/name).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.tolist()),'utf-8')


def table(name,rows):
    if rows:
        OUT.mkdir(parents=True,exist_ok=True)
        with (OUT/name).open('w',encoding='utf-8-sig',newline='') as stream:
            w=csv.DictWriter(stream,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
            w.writeheader()
            w.writerows(rows)


def phi_intervals(theta_deg):
    """Analytic coupled math envelope, from two active limits in each group."""
    theta=np.asarray(theta_deg)
    q=np.stack((np.broadcast_to(PHI0,theta.shape),theta),axis=-1)
    drive,regular=old.lateral.spherical(np.deg2rad(q))
    d=np.rad2deg(drive)
    return np.stack((PHI0-40.-d.min(axis=-1),PHI0+40.-d.max(axis=-1)),axis=-1),regular


def migrate():
    files=dict(source=old.OUT/'第五轮_CAD数学姿态交换.json',
               p0=archive.SW/'P0_03_上部关节窗口与候选姿态.json',
               p1=archive.NATIVE/'N0372_骨架参数与姿态边界.json',
               native=archive.NATIVE/'P1_实体姿态回读.json',
               joint=archive.SW/'P0_02_关节安装面与质量.json')
    src,p0,p1,native,joint=(read(f) for f in files.values())
    R=np.asarray(joint['math_to_cad'])
    assert abs(np.linalg.det(R)-1)<1.e-12 and np.max(abs(R.T@R-np.eye(3)))<1.e-12
    docs=[]
    checks=[]
    for ref,lower,nat in zip(src['poses'],p1['pose_results'],native['pose_results'],strict=True):
        key=ref['label']
        assert key==lower['pose_id']==nat['pose_id']
        a=np.array(ref['phi_theta_deg'])
        B=np.asarray(ref['body_rotation'])
        O=np.array(ref['ball_O_mm'])
        xyz=np.asarray(ref['points_C_D_P_E_W_A_mm'])
        local=(xyz[:,:2]-O[:,None,:])@B
        unit=local/np.linalg.norm(local,axis=-1,keepdims=True)
        angles=np.rad2deg(np.stack((np.arctan2(unit[...,0],-unit[...,2]), np.arccos(unit[...,1])),axis=-1))
        assert np.max(abs(a-angles))<1.e-8 and np.max(abs(B.T@B-np.eye(3)))<1.e-10 and abs(np.linalg.det(B)-1)<1.e-10
        w=np.asarray(ref['active_relative_deg'])
        recalc,reg=old.lateral.spherical(np.deg2rad(angles))
        assert reg.all() and np.max(abs(np.rad2deg(recalc)-w))<1.e-7
        lower_error=np.max(abs(np.asarray(lower['theta_phi_deg'])-a))
        native_error=np.max(abs(np.asarray(nat['active_relative_deg']).reshape(2,2,2)-w))
        assert max(lower_error,native_error)<1.e-8
        sub=[]
        for i,L in enumerate('LR'):
            upper=next(r for r in p0['pose_results'] if r['pose_id']==key and r['leg']==L)
            assert np.max(abs(np.asarray(upper['theta_phi_deg'])[:,::-1]-a[i]))<1.e-8
            assert np.max(abs(np.asarray(upper['active_angles_deg'])-w[i]))<1.e-7
            interval,_=phi_intervals(a[i,:,1])
            groups=[]
            for j in range(2):
                phi,theta=a[i,j]
                groups.append(dict(group=f'G{j+1}',theta_deg=theta,phi_deg=phi,
                    output_axis_unit_math_body=unit[i,j],output_axis_unit_original_cad=R@unit[i,j],
                    active_j1_relative_deg=w[i,j,0],active_j5_relative_deg=w[i,j,1],
                    active_j1_cad_reference_deg=CAD_ZERO[j,0]+w[i,j,0] if j==0 else None,
                    active_j5_cad_reference_deg=CAD_ZERO[j,1]+w[i,j,1] if j==0 else None,
                    G2_simulation_reference_equals_relative=(j==1),
                    allowed_phi_math_at_theta_deg=interval[j],
                    inside_math_coupled_window=bool(85.-1.e-7<=theta<=95.+1.e-7 and
                                                interval[j,0]-1.e-7<=phi<=interval[j,1]+1.e-7)))
            contacts=dict(primary_wheel_thin=ref['wheel_contact_mm'][i],auxiliary_point=ref['caster_contact_mm'][i])
            sub.append(dict(leg=L,ball_center_world_mm=O[i],points_world_mm=dict(zip(('C','D','P','E','W','A'),xyz[i])),
                           leg_plane_normal_world=ref['leg_plane_normal'][i],sole_world_pitch_deg=ref['foot_world_pitch_deg'][i],
                           contact_points_world_mm=contacts,outputs=groups))
        docs.append(dict(pose_id=key,body_origin_world_mm=ref['body_center_mm'],R_world_from_body=B,legs=sub))
        checks.append(dict(pose=key,output_rebuild_max_deg=np.max(abs(a-angles)),
                           actuator_rebuild_max_deg=np.max(abs(np.rad2deg(recalc)-w)),
                           P1_drive_max_deg=native_error,P1_metadata_after_migration_max_deg=lower_error,
                           native_sketch_points_match=bool(np.max(abs(np.asarray(p1['points'][len(checks)])-xyz))<1.e-8),
                           all_in_math_envelope=all(y['inside_math_coupled_window'] for x in sub for y in x['outputs'])))
    sections=[]
    for th in np.arange(85.,95.01,.25):
        p,_=phi_intervals([th,th])
        for j in range(2):
            sections.append(dict(group=f'G{j+1}',theta_deg=th,phi_min_deg=p[j,0],phi_max_deg=p[j,1]))
    historical=archive.read(archive.SW/'P0_03_倾转临界加密.csv')
    diff=max(abs(float(a[k])-b[k.replace('_math','')]) for a in historical for b in sections
             if a['group']==b['group'] and float(a['theta_deg'])==b['theta_deg']
             for k in ('phi_min_math_deg','phi_max_math_deg'))
    assert diff<1.e-6 and all(a['native_sketch_points_match'] and a['all_in_math_envelope'] for a in checks)
    provenance={a:dict(path=str(f),sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for a,f in files.items()}
    header=dict(schema=VERSION,angles_are_named=True,units=dict(length='mm',angle='degree',force='N',torque='N m',mass='kg'),
      conventions=dict(math_world=['X forward','Y lateral','Z up'],R_world_from_body='active, column vector',
      R_original_CAD_from_math_body=R,leg_order=['L (Y negative)','R (Y positive)'],
      mirror='same-hand copies in historical CAD; Y reflection only for symmetric point positions; do not reflect an axial vector as a polar vector',
      actuator_order=['G1.J1/M1','G1.J5/M2','G2.J1/M3','G2.J5/M4'],
      positive_active_rotation='original CAD +X = body -Y; exact hardware channel signs null',
      theta_definition='polar angle from mathematical body +Y',
      phi_definition='atan2(body X, -body Z)',standing_math_phi0_deg=PHI0),
      hardware_per_leg={L:{f'M{k}':dict(hard_limit_deg=None,soft_limit_deg=None,encoder_zero_deg=None,positive_hardware_sign=None)
                           for k in range(1,5)} for L in 'LR'},
      envelope=dict(kind='mathematical coupled same-branch gate',theta_deg=[85.,95.],active_relative_deg=[-40.,40.],
                    continuous_native_full_leg_verified=False, archived_per_group_section_max_error_deg=diff),
      mass_reference=dict(system_kg=15.,joint_motor_measured_kg=.780,motor_count=8,adopt_cad_proxy_mass=False),
      wheel_and_links=src['wheel'],sources=provenance)
    write('B1_Paraxis姿态接口_v2.json',dict(**header,poses=docs))
    table('B1_七姿态自动回归.csv',checks)
    table('B1_数学耦合窗口.csv',sections)
    print('B1',len(checks),diff,flush=True)


if __name__=='__main__':
    migrate()
