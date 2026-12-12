"""Prepare stage-E native SolidWorks replay from complete, synchronized poses."""

import csv
import hashlib
import json
import os
import shutil
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

PROJECT = Path(__file__).resolve().parent
BASE = PROJECT / '足轮双构型联合优化/方案B'
STAGE = BASE / '第五轮_阶段E整机工作空间'
HANDOFF = STAGE / '第三轮实体研究_联合审核交接'
P0 = BASE / '第五轮_实体与载荷联合/SolidWorks'
OLD = BASE / '第五轮_阶段C实体迭代/SolidWorks_实体复核'
OUT = STAGE / 'SolidWorks_第三轮实体边界'
WORK = Path(os.environ['TEMP']) / 'Paraxis_E5'
OLD_WORK = WORK.parent / 'Paraxis_C3'
XYZ = np.eye(3)
X, Y, Z = XYZ
G1 = {'L1','L2','L3','L4','J2_pin','J3_pin','J4_pin','J2_shim','J2_washer','J2_clip',
      'J3_shim','J3_washer','J3_clip','J4_shim','J4_washer','J4_clip'}
MOTORS = ('M1','M2','M3','M4')
PRIMARY = (100,213,214,232,233,235,244,250,253,254,255,263,264,265,295,296,336,337,377,393)
SOURCE = 'E2_45_level_0_41_逐帧.csv'
R_MAIN = 96.4348582458
R_AUX = 62.0805262458


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write(path, value):
    path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def tsv(path, rows):
    with path.open('w',encoding='utf8',newline='') as stream:
        csv.writer(stream,delimiter='\t',lineterminator='\n').writerows(rows)


def unit(direction):
    return direction/np.linalg.norm(direction)


def turn(angle, axis):
    return Rotation.from_rotvec(np.deg2rad(angle)*axis).as_matrix()


def axis(point, direction):
    z=unit(direction)
    x=unit(np.cross(X if abs(z[0])<.8 else Y,z))
    return np.column_stack((x,np.cross(z,x),z)),point


def basis(first, second):
    x=unit(first)
    y=unit(second-x*np.dot(second,x))
    return np.column_stack((x,y,np.cross(x,y)))


def transform(R, p):
    return np.r_[R.T.ravel(),p*.001,1.,0.,0.,0.]


def sgn(value):
    return -1. if value < 0. else 1.


def build(frame, sec, registration, part_ref, joints):
    pose={}
    pitch=frame['pitch_deg']
    B=np.asarray(frame.get('body_R',turn(-pitch,Y)))
    body=np.asarray(frame['body'])
    pose['body_track']=transform(B,body+B@[0,0,66.])
    centers={}
    max_axis_error=0.
    for i,label in enumerate('LR'):
        O=np.asarray(frame['O'][i])
        C,D,P,E,W,A=np.asarray(frame['pts'][i])
        n=unit(np.asarray(frame['n'][i]))
        motor=np.asarray(frame['motor']).reshape(2,2,2)[i]
        target=[registration@B.T@unit(point-O) for point in (C,D)]
        links=[]
        for gi in (0,1):
            j2,j3,j4=[joints[f'L.G{gi+1}.{x}'] for x in ('J2','J3','J4')]
            q1,q5=motor[gi]
            rx1,rx5=turn(q1,X),turn(q5,X)
            if abs(frame['output'][2*i+gi][1]-90.)<1e-7 and abs(q1-q5)<1e-6:
                lp2=lp3=rx1
            else:
                lp2=basis(rx1@j2,target[gi])@basis(j2,j3).T
                lp3=basis(rx5@j4,target[gi])@basis(j4,j3).T
            max_axis_error=max(max_axis_error,np.rad2deg(np.arcsin(min(1.,np.linalg.norm(np.cross(lp2@j3,target[gi]))))),
                               np.rad2deg(np.arcsin(min(1.,np.linalg.norm(np.cross(lp3@j3,target[gi]))))))
            links.append((rx1,lp2,lp3,rx5))
        for k, part in part_ref.items():
            if k in MOTORS:
                R0=XYZ
            else:
                group=0 if k in G1 else 1
                short=k.removeprefix('G2_')
                # The retainers and thrust pin follow their reference link or flange.
                owner=0 if short.startswith(('L1','J2')) else 3 if short.startswith(('L4','J4')) else 2 if short=='L3' else 1
                R0=links[group][owner]
            m=np.asarray(part['transform_CAD_standing'])
            tr=B@registration.T@R0
            pose[label+'.'+k]=transform(tr@m[:9].reshape(3,3).T,O+tr@(1000.*m[9:12]))
        for g,point in enumerate((C,D),1):
            v=unit(point-O)
            pose[f'{label}.pilot{g}']=transform(*axis(O+84.56243344055494*v,v))
            pose[f'{label}.input{g}']=transform(*axis(O+91.56243344055494*v,v))
        for a,b,k in ((C,E,'CPE'),(D,P,'DP')):
            v=unit(b-a)
            pose[label+'.'+k]=transform(*axis(a+12*v,v))
        for k,point in zip('CDPE',(C,D,P,E)):
            pose[f'{label}.{k}_envelope']=transform(*axis(point-10*n,n))
        for k,point,width in (('main',W,28),('aux',A,22)):
            R,p=axis(point-width*n/2,n)
            pose[f'{label}.{k}_wheel']=transform(R[:,[2,0,1]],p)
        pose[label+'.main_hub']=transform(*axis(W-18.25*n,n))
        R=turn(frame['foot_world'][i],Y)
        sole_p=E-R@[0,0,50.]
        pose[label+'.sole']=transform(R,sole_p)
        pose[label+'.ankle_offset']=transform(*axis(sole_p+8*R[:,2],R[:,2]))
        centers[label]=(O,C,D,P,E,W,A,n)
    if max_axis_error>.01:
        raise ValueError(f'J3 registration failed {max_axis_error:.6f} deg at {frame["id"]}')
    return pose,centers


def part_rows(frame, centers, variant):
    added=[]
    hidden=[]
    for i,s in enumerate('LR'):
        O,C,D,P,E,W,A,n=centers[s]
        def add(role,name,R,p):
            if name.startswith('C3_'):
                name='E5_'+name
            added.append(('add',f'{s}.{role}',name,*transform(R,p)))
        cpe=unit(E-C)
        dp=unit(P-D)
        R_cpe=np.column_stack((n,np.cross(cpe,n),cpe))
        R_dp=np.column_stack((n,np.cross(dp,n),dp))
        hidden.append(f'{s}.aux_wheel')
        add('aux_tire','C3_AuxFit_Rotor',*axis(A,n))
        add('aux_axle','C3_AuxFit_ThroughShaft',*axis(A,n))
        add('aux_carrier','C3_AuxFit_Carrier',R_cpe,C)
        for k,d in (('in',-1),('out',1)):
            add(f'aux_thrust_{k}','C3_AuxFit_ThrustRing',*axis(A+d*20.25*n,d*n))
        if frame['category']=='E2_horizontal':
            hidden.append(f'{s}.sole')
            R=turn(frame['foot_world'][i],Y)
            add('sole','E5_sole_rear150_front30',R,E-R@[60.,0.,50.])
        if variant=='current':
            hidden.extend((f'{s}.CPE',f'{s}.DP'))
            add('CPE','C3_CPE_main_fork',R_cpe,C)
            add('DP','C3_DP_axial_return',R_dp,D)
            add('hub_support_A','C3_Main_hub_side_support',*axis(W+18.30*n,n))
            add('hub_support_B','C3_Main_hub_side_support',*axis(W-18.30*n,-n))
    return [('hide',k) for k in hidden]+added


def tests(heavy=False):
    pairs=[]
    faces=[]
    for s in 'LR':
        pairs += [(f'{s}.{a}',f'{s}.{b}') for a,b in (
            ('input2','DP'),('input1','CPE'),('DP','CPE'),('D_envelope','DP'),('P_envelope','DP'),
            ('C_envelope','CPE'),('C_envelope','aux_tire'),('input1','aux_tire'),
            ('aux_tire','aux_carrier'),('aux_tire','aux_axle'),('aux_axle','aux_carrier'),
            ('aux_tire','aux_thrust_in'),('aux_tire','aux_thrust_out'),
            ('main_wheel','DP'),('main_hub','DP'),('main_wheel','CPE'),('main_hub','CPE'),
            ('main_wheel','sole'),('aux_tire','sole'),('sole','CPE'),('ankle_offset','CPE'),
            ('G2_L1','G2_L2'),('G2_L4','G2_L3'),('G2_L2','G2_L3'),
            ('L1','G2_L1'),('L4','G2_L4'),('L2','G2_L2'),('L3','G2_L3'),('L2','G2_L3'),('L3','G2_L2'))]
        pairs += [('body_track',f'{s}.{r}') for r in ('G2_L1','G2_L4','G2_L2','G2_L3','L1','L4')]
        faces += [(f'{s}.{k}') for k in ('L1','L4','G2_L1','G2_L4','main_wheel','main_hub','aux_tire',
                   'C_envelope','D_envelope','P_envelope','E_envelope','sole','CPE','DP')]
        if heavy:
            faces.extend([f'{s}.{k}' for k in ('G2_L2','G2_L3','L2','L3','aux_carrier','aux_axle','aux_thrust_in',
                          'aux_thrust_out','hub_support_A','hub_support_B','input1','input2','ankle_offset')])
    pairs.extend([('L.M3','R.M4'),('L.G2_L1','R.G2_L4'),('L.G2_L4','R.G2_L1')])
    return [('measure',a,b) for a,b in pairs]+[('faces',k) for k in faces]


def horizontal(row):
    h=float(row['height_mm'])
    pitch=float(row['pitch_deg'])
    bx=float(row['world_body_x_mm'])
    points=[[[float(row[f'{s}_{j}_{axis}_mm']) for axis in 'xyz'] for j in 'CDPEWA'] for s in 'LR']
    return dict(id=f'E5_H_{int(row["step"]):03d}',source=SOURCE,category='E2_horizontal',
                step=int(row['step']),stage=row['stage'],body=[bx,0.,h],pitch_deg=pitch,
                O=[[bx,-200.,h],[bx,200.,h]],pts=points,n=[[0.,-1.,0.],[0.,-1.,0.]],
                motor=[float(row[f'M{i}_angle_rel_deg']) for i in range(1,9)],
                output=[[float(row[f'q_{s}{g}']),float(row[f'theta_{s}{g}_deg'])] for s in 'LR' for g in (1,2)],
                foot_world=[float(row[f'{s}_foot_world_deg']) for s in 'LR'],
                ground=[[float(row[f'{s}_{k}']) for k in ('wheel_gap_mm','aux_gap_mm','clearance_mm')] for s in 'LR'],
                folds=[[float(row.get(f'{s}_{k}_deg',0.)) for k in ('ODP','OCP','CPD','EPD')] for s in 'LR'],
                holding_Nm=[[float(row.get(f'{s}_sole_{k}_hold_Nm') or '0') for k in ('roll','pitch','yaw')] for s in 'LR'],
                mode=[row[f'{s}_mode'] for s in 'LR'])


def spatial(approval):
    frames=[]
    for key, block in approval['spatial_comparisons'].items():
        for anchor in block['poses']:
            height=anchor['height_mm']
            body=[1000.*v for v in anchor['body_pose'][:2]]+[height]
            frames.append(dict(id=f'E5_S_{key}_{anchor["step"]:03d}',source=anchor['path'],category=anchor['category'],
                               step=anchor['step'],stage=anchor['stage'],body=body,
                               pitch_deg=anchor['pitch_deg'],body_R=anchor['body_rotation_world_from_local'],
                               O=anchor['O_xyz_mm'],pts=anchor['CDPEWA_xyz_mm'],n=anchor['leg_plane_normals_world'],
                               motor=anchor['actuators_deg'],output=anchor['phi_theta_deg'],foot_world=[0.,0.],
                               ground=[[None,None,0.],[None,None,0.]],
                               additional_math_evidence={k:anchor.get(k) for k in (
                                   'torques_Nm','point_status','ankle_angles_deg','ankle_axes_world','external_holding_axis_Nm')}))
    return frames


def theta90_upper_window(parts,joints,registration):
    """Same-frame upper stress witnesses, including simultaneous signed edges."""
    result=[]
    for first,second in ((-20,-20),(20,20),(-40,-40),(40,40),(-45,-45),(45,45),
                         (-50,-50),(50,50),(-45,45),(45,-45),(-50,50),(50,-50)):
        role={}
        for k,part in parts.items():
            group=0 if k in G1 else 1
            angle=(first,second)[group]
            rot=XYZ if k in MOTORS else turn(angle,X)
            m=np.asarray(part['transform_CAD_standing'])
            nT=registration.T@rot
            role['L.'+k]=transform(nT@m[:9].reshape(3,3).T,nT@(1000.*m[9:12])+[0,-200,450])
        role['body_track']=transform(XYZ,np.array([0.,0.,516.]))
        result.append((f'E5_U_{first:+03d}_{second:+03d}',role))
    return result


def sweep_inputs(by_step,parts,joints,registration,other_frames):
    scope=('G2_L1','G2_L4','G2_L2','G2_L3','L1','L2','L3','L4','input1','input2',
           'CPE','DP','sole','ankle_offset','main_wheel','aux_tire','C_envelope','aux_carrier')
    pairs=[('body_track',f'{s}.{k}') for s in 'LR' for k in ('G2_L1','G2_L4','G2_L2','G2_L3')]
    upper=('L1','L2','L3','L4')
    pairs += [(f'{s}.{a}',f'{s}.G2_{b}') for s in 'LR' for a in upper for b in upper]
    pairs += [(f'{s}.{a}',f'{s}.{b}') for s in 'LR' for a,b in (('G2_L1','G2_L2'),('G2_L4','G2_L3'),
              ('G2_L2','G2_L3'),('input2','DP'),('input1','CPE'),('DP','CPE'),('main_wheel','DP'),
              ('sole','CPE'),('sole','main_wheel'),('sole','aux_tire'),('ankle_offset','CPE'),('C_envelope','aux_tire'),
              ('aux_carrier','aux_tire'))]
    output=[]
    for frame in [horizontal(by_step[k]) for k in sorted(by_step)]+other_frames:
        pose,center=build(frame,'current',registration,parts,joints)
        raw=[]
        for role,tr in pose.items():
            key=role.split('.')[-1]
            if key not in scope and key!='body_track':
                continue
            if key in ('aux_tire','CPE','DP'):
                continue
            if key=='sole' and frame['category']=='E2_horizontal':
                continue
            if key in parts:
                stem='R5_'+Path(parts[key]['component_file']).stem
            else:
                stem={'body_track':'R5_Track_stock','input1':'R5_OC_shaft','input2':'R5_OD_shaft',
                      'sole':'R5_Sole','ankle_offset':'R5_Ankle_offset_envelope','main_wheel':'R5_Main_wheel',
                      'C_envelope':'R5_Lower_axis_envelope'}[key]
            raw.append((role,'E5_'+stem,'body',tr))
        for row in part_rows(frame,center,'current'):
            if row[0]=='add' and row[1].split('.')[-1] in scope:
                raw.append((row[1],row[2],'body',row[3:]))
        output.append((frame['id'],raw))
    for tag,pose in theta90_upper_window(parts,joints,registration):
        raw=[]
        for role,tr in pose.items():
            key=role.split('.')[-1]
            if key=='body_track':
                stem='R5_Track_stock'
            elif key in scope:
                stem='R5_'+Path(parts[key]['component_file']).stem
            else:
                continue
            raw.append((role,'E5_'+stem,'body',tr))
        output.append((tag,raw))
    narrow=[]
    part=parts['G2_L1']
    base_tf=np.asarray(part['transform_CAD_standing'])
    for degree in np.r_[np.arange(36.,42.01,.1),45.,50.,-45.,-50.]:
        R0=registration.T@turn(degree,X)
        p=[0.,-200.,450.]+R0@(1000.*base_tf[9:12])
        tag=f'E5_T_{degree:+05.1f}'
        narrow.append((tag,[('body_track','E5_R5_Track_stock','body',transform(XYZ,np.array([0.,0.,516.]))),
                           ('L.G2_L1','E5_R5_'+Path(part['component_file']).stem,'body',
                            transform(R0@base_tf[:9].reshape(3,3).T,p))]))
    output.extend(narrow)
    import paraxis_staged_foot as staged
    import paraxis_staged_paths as staged_paths
    metas={}
    for base_step in (100,254):
        frame=horizontal(by_step[base_step])
        for theta in ((85.,85.),(85.,95.),(95.,85.),(95.,95.)):
            q=np.asarray(frame['output']).copy().reshape((2,2,2))
            q[:,:,1]=[theta,theta]
            qm=np.deg2rad(q)
            p,n,o,w,a,ok=staged.m.positions(staged_paths.d,qm,0.,0.)
            if not np.all(ok):
                continue
            motor,_=staged.m.spherical(qm,staged_paths.d)
            f=dict(frame,output=q.reshape(-1,2).tolist(),motor=np.rad2deg(motor).ravel().tolist(),
                   O=(1000.*o+np.asarray(frame['body'])).tolist(),pts=(1000.*p+np.asarray(frame['body'])).tolist(),
                   n=n.tolist())
            pose,_=build(f,'current',registration,parts,joints)
            raw=[]
            for role,tr in pose.items():
                key=role.split('.')[-1]
                if key=='body_track':
                    stem='R5_Track_stock'
                elif key in parts and key in scope:
                    stem='R5_'+Path(parts[key]['component_file']).stem
                else:
                    continue
                raw.append((role,'E5_'+stem,'body',tr))
            tag=f'E5_V_{base_step}_{theta[0]:.0f}_{theta[1]:.0f}'
            output.append((tag,raw))
            metas[tag]={'outputs_deg':q.tolist(),'motors_relative_deg':f['motor'],
                        'scope':'reconstructed coupled theta envelope, finite body check, fixed assembly branch'}
    write(OUT/'E5_本体θ敏感性输入.json',metas)
    tsv(WORK/'Sweep.tsv',[('pair',a,b) for a,b in pairs]+[(key,tag,role,name,*tr)
             for tag,group in output for role,name,key,tr in group])


def prepare():
    approval=read(HANDOFF/'实体优先姿态_v1.json')
    for name,digest in approval['source_hashes'].items():
        assert hashlib.sha256((STAGE/name).read_bytes()).hexdigest()==digest
    source=read(P0/'P0_02_关节安装面与质量.json')
    raw=read(OLD_WORK/'Read.json')
    actual=read(WORK/'Read.json')
    assert raw['path']==actual['path']
    reference=read(BASE/'第五轮_阶段B数学与实体准备/B5_第二轮实体任务输入_v2.json')
    registration=np.asarray(reference['common_frame']['R_original_CAD_from_math_body'])
    joints={a['id']:np.asarray(a['unit_axis']) for a in source['joints']}
    parts={k:v for k,v in source['mass_properties']['parts'].items() if k.startswith('G2_') or k in G1 or k in MOTORS}
    for p in (OUT,OUT/'Parts',OUT/'原生测量数据'):
        p.mkdir(exist_ok=True,parents=True)
    stock=('AuxFit_Rotor','AuxFit_ThroughShaft','Aux_outboard_carrier','AuxFit_Carrier','AuxFit_ThrustRing',
           'CPE_main_fork','DP_axial_return','Main_hub_side_support','Cardan_cross',
           'Cardan_direct_sole','Cardan_roll_yoke','Cardan_pitch_yoke','legacy_R5_B_roll_anchor',
           'legacy_R5_B_roll_pitch_gimbal','legacy_R5_A_B_ankle_sole','legacy_R5_pitch_pin','legacy_R5_roll_pin')
    for key in stock:
        source=OLD/'Parts'/f'C3_{key}.SLDPRT'
        target=OUT/'Parts'/f'E5_{source.name}'
        if not target.exists():
            shutil.copy2(source,target)
    mappings=read(WORK/'ModelMap.json')
    by_step={int(r['step']):r for r in read_csv(STAGE/SOURCE)}
    frames=[horizontal(by_step[k]) for k in PRIMARY]
    spatial_frames=spatial(approval)
    # The historical B4 contacts preserve the old local x origin and centered sole.
    historic=read(OLD_WORK/'GroundInput.json')
    for idx in (158,159,160,793,794,795):
        a=historic[str(idx)]
        fo=a['legs']
        qq=np.asarray([v['active_relative_deg'] for v in fo]).reshape(-1)
        pts=np.asarray([v['C_D_P_E_W_A_world_mm'] for v in fo])
        OO=np.asarray([v['O_world_mm'] for v in fo])
        B=turn(-a['pitch_deg'],Y)
        bq=np.einsum('ij,lkj->lki',B.T,pts[:,:2]-OO[:,None])
        outputs=np.stack((np.rad2deg(np.arctan2(bq[...,0],-bq[...,2])),np.full((2,2),90.)),axis=-1)
        old_r=read(OLD_WORK/f'C3_N0372_step{idx:04d}_base.json')
        ground=[[old_r['bounds_mm'][s+'.'+role][2] for role in ('main_wheel','aux_wheel','sole')] for s in 'LR']
        frames.append(dict(id=f'E5_R_{idx:04d}',category='B4_C2_regression',source='B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv',
                      step=idx,stage=a['stage'],body=[0.,0.,a['height_mm']],pitch_deg=a['pitch_deg'],
                      O=OO.tolist(),pts=pts.tolist(),n=[v['wheel_axis_world'] for v in fo],motor=qq.tolist(),
                      foot_world=[v['foot_world_pitch_deg'] for v in fo],output=outputs.reshape(-1,2).tolist(),ground=ground))
    for step in (792,796):
        b4=BASE/'第五轮_阶段B数学与实体准备/B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv'
        row=read_csv(b4)[step]
        revised=horizontal(dict(row,world_body_x_mm='0',**{f'{s}_{x}_{d}_mm':'0' for s in 'LR' for x in 'CDPEWA' for d in 'xyz'}))
        # Complete adjacent regression poses with the same analytical lower geometry.
        import paraxis_staged_foot as staged
        import paraxis_staged_paths as staged_paths
        q=np.deg2rad(np.asarray(revised['output'])).reshape(2,2,2)
        p, normal, o, _, _, ok=staged.m.positions(staged_paths.d,q,np.deg2rad(revised['pitch_deg']),0.)
        assert np.all(ok)
        vec=np.array([0.,0.,float(row['height_mm'])])
        revised.update(id=f'E5_R_{step:04d}',category='B4_C2_regression',source=b4.name,
                       O=(1000.*o+vec).tolist(),pts=(1000.*p+vec).tolist(),n=normal.tolist())
        frames.append(revised)
    frames.extend(spatial_frames)
    tasks=[]
    for f in frames:
        pose,centers=build(f,'current',registration,parts,joints)
        assert set(pose)==set(mappings)
        tags=['current']+(['comparison'] if f['step'] in (159,213,254,264,295,393,794) else [])
        for variant in tags:
            name=f['id']+('_ref' if variant=='comparison' else '')
            fmt=[('source',actual['path'])]+[('base',mappings[k],k,*t) for k,t in pose.items()]
            fmt+=part_rows(f,centers,variant)
            fmt+=tests(f['step'] in (213,254,264,295,393,794))
            tsv(WORK/(name+'.tsv'),fmt)
            tasks.append(dict(frame=f,tag=name,variant=variant))
    tsv(WORK/'Stock.tsv',[('part','E5_sole_rear150_front30'),
             ('+','box',0,0,0,*X,*Y,*Z,180,100,8)])
    hashes={str(k):hashlib.sha256(k.read_bytes()).hexdigest()
            for k in {Path(actual['path']),*(Path(x['path']) for x in actual['components']),*(OLD/'Parts').glob('*.SLDPRT')}}
    if (WORK/'SourcesBefore.json').is_file():
        assert hashes==read(WORK/'SourcesBefore.json')
    else:
        write(WORK/'SourcesBefore.json',hashes)
    write(WORK/'Plan.json',tasks)
    sweep_inputs(by_step,parts,joints,registration,[f for f in frames if f['category']!='E2_horizontal'])
    print(f'Ready for native replay: {len(tasks)} models')


if __name__=='__main__':
    prepare()
