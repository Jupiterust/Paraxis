"""Uniform-wrench mapping, machine-readable CAD poses and short-load candidate."""

from dataclasses import asdict
import csv
import json

import numpy as np
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation

import paraxis_round4_joint as joint
import paraxis_round4_lateral as lateral
import paraxis_round4_support as support
import paraxis_staged_foot as foot
import paraxis_staged_paths as paths


OUT = lateral.OUT.parent / '第五轮_实体与载荷联合' / '数值研究'
SC = lateral.Scenario()
G = foot.m.G


def read_content(name):
    return json.loads((lateral.OUT / name).read_text('utf-8'))


def read_frames(name):
    with (lateral.OUT / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write_json(name, data):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(data, ensure_ascii=False, indent=2, default=lambda x: x.tolist()), 'utf-8')


def write_csv(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    foot.m.r2.csv_rows(OUT / name, rows)


def poses():
    reference=np.array(read_content('P0_姿态与敏感性.json')[0]['pose'])
    optimum=np.array(read_content('P0_单足最小电机与提前支持.json')['singles'][0]['result']['x'])
    return np.array([.038,0.,0.,0.,0.,0.,0.]),reference,optimum


def mapping(x, label):
    g=lateral.geometry(x,SC)
    v=support.static_state(g,SC)
    ai=v['AA'][1]
    je=v['J'][1,3]
    mapping_matrix=np.linalg.inv(v['dec'][1].T)
    R=g['world_R'][0]
    kinematics=np.vstack((je,ai))
    actual_moment=np.cross(v['cg']-v['feet'][1], [0.,0.,SC.mass*G])
    common_moment=np.zeros(3)
    cases=[]
    for tag,M in (('identical_Fz_at_E_line',common_moment),('balanced_Fz_through_system_COM',actual_moment)):
        force=np.array([0.,0.,SC.mass*G])
        torque_force=je.T@force
        torque_moment=ai.T@M
        applied=torque_force+torque_moment
        at_motor=v['dec'][1]@applied
        external=-(at_motor+v['gravity'][1])
        cases.append(dict(case=tag,external_wrench_at_E=np.r_[force,M],fiver_force_Nm=torque_force,
                          fiver_moment_Nm=torque_moment,fiver_total_Nm=applied,active_contact_Nm=-at_motor,
                          active_gravity_compensation_Nm=-v['gravity'][1],active_right_Nm=external,
                          active_left_Nm=-v['gravity'][0],peak_Nm=np.max(abs(external))))
    fiver_sigma=np.linalg.svd(je,compute_uv=False)
    per_group=[np.linalg.svd(v['dec'][1][i:i+2,i:i+2],compute_uv=False) for i in (0,2)]
    phase=v['phase'].reshape(2,4)[1]
    check=[]
    for i in range(4):
        q=v['q'].copy()
        q[1].flat[i]+=1.e-6
        lam,_=foot.m.spherical(q,lateral.D)
        check.append((lam[1].flatten()-phase)/1.e-6)
    discrepancy=np.max(abs(np.array(check).T-mapping_matrix))
    assert discrepancy<5e-5
    lever=np.cross(v['xyz'][1,0]-v['hip'][1],v['xyz'][1,1]-v['hip'][1])
    return dict(label=label,body_pose=x,foot_E_world_m=v['feet'][1],COM_world_m=v['cg'],wrench_axis_order='Fx,Fy,Fz,Mx,My,Mz',
                q_order='phi1,theta1,phi2,theta2',J_lower_world=kinematics,d_active_d_q=mapping_matrix,
                d_q_d_active=v['dec'][1].T,J_combined_world=kinematics@v['dec'][1].T,
                vertical_foot_speed_gain_m_per_rad=je[2],lower_translation_singular_values=fiver_sigma,
                sphere_inverse_singular_values=per_group,virtual_work_derivative_difference=discrepancy,
                lower_transmission_sine=g['angle_sine'][0,1],sphere_angles_deg=np.rad2deg(v['q'][1]),
                relative_drive_angles_deg=np.rad2deg(phase),cases=cases)


def anchors_snapshot(label,g,x,sc):
    return dict(label=label,frame='math_world_x_forward_y_lateral_z_up',body_center_mm=1000*np.r_[x[:2],sc.height],
                body_rotation=g['world_R'][0],ball_O_mm=1000*g['hip'][0],points_C_D_P_E_W_A_mm=1000*g['points'][0],
                leg_plane_normal=g['norm'][0],wheel_contact_mm=1000*g['w'][0],caster_contact_mm=1000*g['a'][0],
                phi_theta_deg=np.rad2deg(g['q'][0]),active_relative_deg=np.rad2deg(g['N'][0]),
                COM_mm=1000*g['com'][0],foot_world_pitch_deg=[0.,0.])


def cad_export():
    a,b,c=poses()
    hits=[anchors_snapshot(n,lateral.geometry(x,SC),x,SC) for n,x in
          zip(('800_parallel','lateral_transfer_half','ideal_single_24Nm','ideal_single_22Nm'),
              (a,(a+b)/2,b,c))]
    records=read_frames('397mm_首触与镜像参考联合_CoP5_mu45.csv')
    gate=next(r for r in records if r['L_mode']=='EW' and abs(float(r['LW_Fz_N']))<1e-8)
    for tag,row in (('800_staggered',records[0]),('394_touch',gate),('450_four_wheels',records[-1])):
        q=np.deg2rad([[[float(row[f'q_{leg}{i+1}']),float(row[f'theta_{leg}{i+1}_deg'])] for i in range(2)]
                    for leg in 'LR'])
        pitch=np.deg2rad(float(row['pitch_deg']))
        h=float(row['height_mm'])
        st=foot.prepare(paths.d,q,pitch)
        z=np.array([0.,0.,h])
        ptx=1000*st['xyz']+z
        hits.append(dict(label=tag,frame='math_world_x_forward_y_lateral_z_up',body_center_mm=z,
                         body_rotation=Rotation.from_euler('y',-pitch).as_matrix(),ball_O_mm=1000*st['hip']+z,
                         points_C_D_P_E_W_A_mm=ptx,leg_plane_normal=st['n'],
                         wheel_contact_mm=1000*st['w']+z,caster_contact_mm=1000*st['a']+z,
                         phi_theta_deg=np.rad2deg(q),active_relative_deg=np.rad2deg(st['phi']),
                         foot_world_pitch_deg=[float(row[leg+'_foot_world_deg']) for leg in 'LR'],
                         foot_min_ground_clearance_mm=[float(row[leg+'_clearance_mm']) for leg in 'LR']))
    w=dict(main_radius_mm=lateral.D.radius*1000,main_CE_ratio=lateral.D.wheel_ratio,aux_radius_mm=lateral.D.aux_radius*1000,
           aux_signed_c_forward_and_n_cross_forward_mm=lateral.D.caster_offset*1000,
           center_track_mm=400.,ankle_from_flat_sole_mm=50.,sole_length_mm=180.,sole_width_mm=100.,
           candidate_link_lengths_mm=dict(OC=lateral.D.lengths[0]*1000,OD=lateral.D.lengths[1]*1000,
                CP=lateral.D.lengths[2]*lateral.D.row[4]*1000,PE=lateral.D.lengths[2]*(1-lateral.D.row[4])*1000,
                DP=lateral.D.lengths[3]*1000,CE=lateral.D.lengths[2]*1000))
    write_json('第五轮_CAD数学姿态交换.json',dict(source='N0372 准静态数学模型',legs_order=['L','R'],
        group_order=['OC','OD'],relative_motor_angle_origin='per group phi -70 / +65 degrees at theta 90',
        coordinate_units='mm,deg', wheel=w,poses=hits))
    flattened=[]
    for case in hits:
        for leg,name in enumerate('LR'):
            p=list(case['points_C_D_P_E_W_A_mm'][leg])
            p.insert(0,case['ball_O_mm'][leg])
            for k,coord in zip(('O','C','D','P','E','W_hub','A_hub'),p):
                flattened.append(dict(pose=case['label'],leg=name,point=k,X_mm=coord[0],Y_mm=coord[1],Z_mm=coord[2]))
    write_csv('第五轮_CAD铰心坐标.csv',flattened)


def coupled_path(x_terminal, count=161):
    origin=poses()[0]
    live=[]
    for i,t in enumerate(np.linspace(0.,1.,count)):
        x=(1-t)*origin+t*x_terminal
        g=lateral.geometry(x,SC)
        if not g['reg'][0] or np.min(g['error']) < -1.e-7:
            return dict(status='geometry',failing_index=i),None
        st=support.static_state(g,SC)
        opt=support.support(st,SC,level='Short',normal=(0.,None) if i==count-1 else (None,None),
                            mu=.50,want=None,matrix=True)
        live.append((x,g,st,opt))
    models=[r[3] for r in live]
    info,offset=joint.couple(models,2.5,2.5)
    if not info.success:
        no=[i for i,k in enumerate(models) if not linprog(np.zeros(len(k['bounds'])),A_eq=k['eq'],b_eq=k['b'],
                 A_ub=k['ub'],b_ub=k['u'],bounds=k['bounds'],method='highs').success]
        return dict(status='force',failed_pointwise=no,solver=info.message),None
    values=[]
    for i,(x,g,s,a) in enumerate(live):
        v=info.x[offset[i]:offset[i+1]]
        f=np.einsum('ijkl,l->ijk',a['force'],v)
        tau=-(a['m_motor']@v+a['g_motor'])
        row=dict(sample=i,path_s=i/(count-1),left_Fz_N=f[0,0,2],right_Fz_N=f[1,0,2],
              COM_X_mm=1000*s['cg'][0],COM_Y_mm=1000*s['cg'][1],COM_Z_mm=1000*s['cg'][2],
              body_X_mm=1000*x[0],body_Y_mm=1000*x[1],body_roll_deg=np.rad2deg(x[2]),
              body_pitch_deg=np.rad2deg(x[3]),body_yaw_deg=np.rad2deg(x[4]),plane_L_rad=x[5],plane_R_rad=x[6])
        for leg,name in enumerate('LR'):
            for k,axis in enumerate('xyz'):
                row[f'{name}_F{axis}_N']=f[leg,0,k]
            for k,axis in enumerate('xyz'):
                row[f'{name}_M{axis}_Nm']=(a['ankle'][leg]@v)[k]
        for k in range(8):
            row[f'M{k+1}_Nm']=tau[k]
            row[f'M{k+1}_angle_rel_deg']=np.rad2deg(s['phase'][k])
        values.append(row)
    return dict(status='pass',samples=count,terminal_left_N=values[-1]['left_Fz_N'],
               peak_Nm=max(abs(r[f'M{i}_Nm']) for r in values for i in range(1,9))),values


def main():
    _,b,c=poses()
    a=mapping(b,'24.02_Nm')
    d=mapping(c,'22.1_Nm')
    write_json('统一载荷_五杆与球面雅可比.json',dict(scenario=asdict(SC),pose_A=a,pose_B=d))
    table=[]
    for item in (a,d):
        for scenario in item['cases']:
            for k in range(4):
                table.append(dict(pose=item['label'],load=scenario['case'],motor=f'R{k+1}',
                                  quint_force_Nm=scenario['fiver_force_Nm'][k],
                                  quint_moment_Nm=scenario['fiver_moment_Nm'][k],
                                  motor_contact_Nm=scenario['active_contact_Nm'][k],
                                  motor_gravity_Nm=scenario['active_gravity_compensation_Nm'][k],
                                  motor_total_Nm=scenario['active_right_Nm'][k]))
    write_csv('统一载荷_力矩分解.csv',table)
    cad_export()
    notes={}
    for label,pose in (('24Nm',b),('22Nm',c)):
        out,rows=coupled_path(pose)
        notes[label]=out
        if rows:
            write_csv(f'短时单足候选_{label}_准静态.csv',rows)
    write_json('短时单足候选_接触路径.json',notes)
    print([(m['label'],[v['peak_Nm'] for v in m['cases']]) for m in (a,d)],notes)


if __name__=='__main__':
    main()
