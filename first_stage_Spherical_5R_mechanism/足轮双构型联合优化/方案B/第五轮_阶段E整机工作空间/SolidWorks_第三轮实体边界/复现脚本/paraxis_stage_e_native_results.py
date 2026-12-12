"""Export native stage-E geometry, traceability, and acceptance results."""

from collections import defaultdict
from pathlib import Path
import csv
import hashlib
import math
import re
import shutil

import numpy as np
from PIL import Image

from paraxis_stage_e_native import BASE, HANDOFF, OLD, OUT, P0, STAGE, WORK, R_AUX, R_MAIN, read, turn, write, Y

VOLUME_EPS=1e-6
CONCEPT_GAP=.50


def itempair(a,b):
    return tuple(sorted((a,b)))


def classify(a,b,v):
    side_a,_,body_a=a.partition('.')
    side_b,_,body_b=b.partition('.')
    k=itempair(body_a,body_b)
    if a=='body_track' or b=='body_track':
        return '横梁占位相交' if v>VOLUME_EPS else '横梁占位净距'
    if side_a!=side_b:
        return '跨腿交体' if v>VOLUME_EPS else '跨腿实体'
    history={itempair(a,b) for a,b in (('J2_pin','L2'),('J4_shim','L3'),('J4_pin','L3'))}
    if k in history and v<.01:
        return 'B原生轴向微交体'
    expected={itempair(a,b) for a,b in (
        ('main_wheel','main_hub'),('CPE','P_envelope'),('CPE','C_envelope'),('CPE','E_envelope'),
        ('DP','D_envelope'),('DP','P_envelope'),('input1','C_envelope'),('input2','D_envelope'),
        ('ankle_offset','E_envelope'),('ankle_offset','sole'),('CPE','aux_carrier'),
        ('CPE','hub_support_A'),('CPE','hub_support_B'),('cross','pitch_yoke'),('cross','roll_yoke'))}
    if k in expected:
        return '装配占位共体或预期贴合'
    if v>VOLUME_EPS:
        return '非配合交体'
    return '非配合净距'


def curve(x,y):
    return np.rad2deg(np.arctan2(np.linalg.norm(np.cross(x,y)),abs(np.dot(x,y))))


def unit(q):
    q=np.asarray(q)
    return q/np.linalg.norm(q)


def axis_read(body,center,expect,radius):
    cylinders=[a for a in body['faces'] if a['kind']=='cylinder' and abs(a['radius_mm']-radius)<.005]
    if not cylinders:
        return None
    point=np.asarray(center)
    normal=unit(expect)
    f=min(cylinders,key=lambda a:np.linalg.norm(np.cross(a['n'],point-np.asarray(a['p_mm'])))+
               .05*curve(normal,a['n']))
    p=np.asarray(f['p_mm'])
    n=unit(f['n'])
    if np.dot(n,normal)<0:
        n=-n
    projection=p+n*np.dot(n,point-p)
    center_error=np.linalg.norm(projection-point)
    if abs(n[1])>1.-1e-10:
        box=body.get('box_mm',body.get('bounds_mm'))
        center_y=.5*(box[1]+box[4])
        axial=projection+n*(center_y-projection[1])/n[1]
        center_error=np.linalg.norm(axial-point)
    else:
        axial=None
    return dict(center_mm=None if axial is None else axial.tolist(),expected_center_mm=point.tolist(),
                closest_axis_point_to_expected_center_mm=projection.tolist(),unit_axis=n.tolist(),
                cylinder_ref_mm=p.tolist(),radius_mm=f['radius_mm'],center_or_line_error_mm=float(center_error),
                axis_error_deg=float(curve(n,normal)),
                center_error_basis='solid Y finite span' if axial is not None else 'native cylinder axis line')


def actuator(model,f,reg,ref):
    B=np.asarray(f.get('body_R',turn(-f['pitch_deg'],Y)))
    records=[]
    for i,s in enumerate('LR'):
        for g,j,flange,pin in ((1,1,'L1','J2'),(1,5,'L4','J4'),(2,1,'G2_L1','J2'),(2,5,'G2_L4','J4')):
            target=f['motor'][i*4+(g-1)*2+int(j==5)]
            expect=np.asarray(ref[f'L.G{g}.{pin}']['unit_axis'])
            candidates=[q for q in model['features'][s+'.'+flange]['faces'] if q['kind']=='cylinder'
                        and 2.48<q['radius_mm']<2.60]
            def alignment(q):
                test=reg@B.T@unit(q['n'])
                return abs(abs(test[0])-abs(expect[0]))-q['area_mm2']*1e-9
            candidate=min(candidates,key=alignment) if candidates else None
            if candidate is not None:
                test=reg@B.T@unit(candidate['n'])
                if test[0]*expect[0]<0.:
                    test=-test
                a=lambda x:np.rad2deg(np.arctan2(x[2],x[1]))
                delta=(a(test)-a(expect)+180)%360-180
            else:
                delta=None
                test=None
            zero=ref[f'L.G{g}.J{j}']
            ref_deg=zero['cad_center_angle_deg']
            records.append(dict(leg=s,group=f'G{g}',joint=f'J{j}',math_rel_deg=target,
                native_rel_deg=delta,relative_readback_error_deg=None if delta is None else delta-target,
                native_historical_CAD_angle_deg=None if g==2 or delta is None else ref_deg+delta,
                native_G2_standing_reference_angle_deg=delta if g==2 else None,
                native_passive_bore_azimuth_from_positive_CAD_Y_deg=None if test is None else float(a(test)),
                mechanical_stop_deg=None,software_limit_deg=None,encoder_zero_deg=None,
                act_axis_point_world_mm=(np.asarray(f['O'][i])+B@reg.T@np.asarray(zero['point_mm'])).tolist(),
                act_unit_axis_world=(B@reg.T@np.asarray(zero['unit_axis'])).tolist(),
                cylinder_point_world_mm=None if candidate is None else candidate['p_mm'],
                cylinder_unit_axis_world=None if candidate is None else candidate['n']))
    return records


def sphere_outputs(model, frame):
    B=np.asarray(frame.get('body_R',turn(-frame['pitch_deg'],Y)))
    result=[]
    for i,s in enumerate('LR'):
        O=np.asarray(frame['O'][i])
        for k,r in enumerate((s+'.L2',s+'.G2_L2')):
            wanted=unit(np.asarray(frame['pts'][i][k])-O)
            detail=model['features'].get(r)
            theta_phi=frame['output'][2*i+k]
            radial=None
            source=None
            output=None
            if detail is not None:
                bins=[v for v in detail['faces'] if v['kind']=='cylinder' and 1.8<v['radius_mm']<3.3]
                if bins:
                    v=min(bins,key=lambda z:curve(wanted,z['n'])+.5*np.linalg.norm(np.cross(np.asarray(z['p_mm'])-O,z['n'])))
                    out=unit(v['n'])
                    if np.dot(out,wanted)<0.:
                        out=-out
                    local=B.T@out
                    output=[float(np.rad2deg(np.arctan2(local[0],-local[2]))),
                            float(np.rad2deg(np.arccos(np.clip(local[1],-1.,1.))))]
                    radial=float(np.linalg.norm(np.cross(np.asarray(v['p_mm'])-O,out)))
                    source=dict(component=r,axis_world=out.tolist(),point_mm=v['p_mm'],radius_mm=v['radius_mm'])
            result.append(dict(leg=s,group=k+1,math_phi_theta_deg=theta_phi,
                               native_phi_theta_deg=output,ball_center_axis_residual_mm=radial,surface=source))
    return result


def tensor(properties):
    m=np.asarray(properties['inertia_SW_api_kg_m2']).reshape(3,3)
    return (2*np.diag(np.diag(m))-m).tolist()


def baseline_mass():
    evidence=read(WORK/'Read.json')
    center=np.asarray(evidence['mass']['CoM_mm'])
    sum_parts_mass=0.
    inertia=np.zeros((3,3))
    data=[]
    for r in evidence['components']:
        m=r['properties']
        tf=np.asarray(r['transform'])
        R=tf[:9].reshape(3,3).T
        pt=R@np.asarray(m['CoM_mm'])+1000.*tf[9:12]
        dp=(pt-center)*.001
        I=np.asarray(tensor(m))
        mass=float(m['mass_kg'])
        inertia+=R@I@R.T+mass*(dp@dp*np.eye(3)-np.outer(dp,dp))
        sum_parts_mass+=mass
        data.append(dict(source_assembly=evidence['path'],component=r['name'],part_path=r['path'],local_mass_kg=mass,
                         local_com_mm=m['CoM_mm'],assembly_com_mm=pt.tolist(),density_kg_m3=m['density_kg_m3'],
                         material=m['material'] or None,inertia_local_com_kg_m2=I.tolist(),configuration=m['configuration']))
    error=float(np.linalg.norm(inertia-tensor(evidence['mass'])))
    assert error<1e-9
    return data,dict(component_count=len(data),sum_mass_kg=sum_parts_mass,
                     native_mass_kg=evidence['mass']['mass_kg'],inertia_verify_residual_kg_m2=error)


def export_csv(path,rows):
    if not rows:
        return
    cols=list(dict.fromkeys(k for a in rows for k in a))
    with path.open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,cols)
        w.writeheader()
        w.writerows(rows)


def simplify(model, task, reg, ref):
    f=task['frame']
    slim={k:model[k] for k in ('id','filename','num_unsuppressed','references','mass','hits','pairs')}
    slim['category']=f['category']
    slim['step']=f['step']
    slim['variant']=task['variant']
    slim['pose']=f
    hits=slim['hits']
    for b in hits+slim['pairs']:
        b['classification']=classify(*b['pair'],b['volume_mm3'])
    slim['new_blocking_interferences']=sum(q['volume_mm3']>VOLUME_EPS and q['classification'] in (
        '非配合交体','跨腿交体','横梁占位相交') for q in hits)
    slim['mass']['inertia_at_com_kg_m2']=tensor(slim['mass'])
    slim['mass']['qualified_actual_mass']=None
    slim['actuators']=actuator(model,f,reg,ref)
    slim['native_spherical_outputs']=sphere_outputs(model,f)
    slim['axes']={}
    slim['ground']={}
    for i,leg in enumerate('LR'):
        p=f['pts'][i]
        n=f['n'][i]
        for key,r,origin in zip(('C_envelope','D_envelope','P_envelope','E_envelope','main_wheel','aux_tire'),
                                (6.,6.,6.,6.,R_MAIN,R_AUX),p):
            role=leg+'.'+key
            datum=axis_read(model['features'][role],origin,n,r)
            if key=='aux_tire' and datum is not None:
                datum['twin_band_axis_station_limits_mm']=[[-20,-12],[12,20]]
            slim['axes'][role]=datum
        for j,k in enumerate(('main_wheel','aux_tire','sole')):
            role=leg+'.'+k
            expected=f['ground'][i][j]
            measured=model['bounds_mm'][role][2]
            slim['ground'][role]=dict(native_lowest_mm=measured,math_gap_mm=expected,
                difference_mm=None if expected is None else measured-expected,
                geometry_pass=None if expected is None else abs(measured-expected)<=.1)
    nonref=[Path(r) for r in slim['references'] if Path(r).parent.resolve()!= (OUT/'Parts').resolve()]
    if nonref:
        raise ValueError(f'Unexpected dependencies for {model["id"]}: {nonref}')
    for src in (WORK/f'{model["id"]}.json',):
        shutil.copy2(src,OUT/'原生测量数据'/src.name)
    screenshot=WORK/f'{model["id"]}.bmp'
    if screenshot.exists():
        Image.open(screenshot).convert('RGB').save(OUT/f'{model["id"]}.png',optimize=True)
    return slim


def sweep():
    records=[]
    modes=('SweepTrack','SweepUpper','SweepSegment','SweepRight','SweepRegress',
           'SweepHorizontalUpper','SweepAnkle','Sweep','SweepFocus')
    for file in (WORK/(mode+'.json') for mode in modes):
        if file.is_file():
            records.extend(dict(a,sweep_scope=file.stem) for a in read(file))
    pairs=[]
    for row in records:
        for p in row['pairs']:
            method=row['sweep_scope']
            classification=classify(*p['pair'],p['volume_mm3'])
            if method=='SweepAnkle':
                classification='踝关节活动件交体' if p['volume_mm3']>VOLUME_EPS else '踝关节活动件分离检查'
            pairs.append(dict(id=row['id'],sweep_scope=row['sweep_scope'],a=p['pair'][0],b=p['pair'][1],volume_mm3=p['volume_mm3'],
                     aabb_lower_mm=p['aabb_lower_mm'],explicit_boolean=p['exact_positive_overlap_test'],
                     boolean_code=p['boolean_code'],classification=classification,
                     overlap_pieces=p.get('intersection_pieces')))
    return records,pairs


def same_geometry(native_models, plan):
    frames={a['frame']['step']:a['frame'] for a in plan if a['frame']['category']=='E2_horizontal'}
    measured={v['step']:v['id'] for v in native_models if v['category']=='E2_horizontal' and v['variant']=='current'}
    out=[]
    for a,b in ((213,214),(254,255),(295,296),(336,337),(377,393)):
        if a not in measured and b not in measured:
            continue
        difference={k:float(np.max(abs(np.asarray(frames[a][k])-np.asarray(frames[b][k]))))
                    for k in ('body','O','pts','motor','foot_world','output')}
        assert max(difference.values())<1e-8
        out.append(dict(steps=[a,b],native_models=[measured[x] for x in (a,b) if x in measured],
                        same_geometry_max_coordinate_diff_mm=max(difference[k] for k in ('body','O','pts')),
                        same_geometry_max_angle_diff_deg=max(difference[k] for k in ('motor','foot_world','output')),
                        geometry_equivalent=True,contact_load_state_equivalent=False))
    return out


def main():
    src=read(P0/'P0_02_关节安装面与质量.json')
    ref={a['id']:a for a in src['joints']}
    b=read(BASE/'第五轮_阶段B数学与实体准备/B5_第二轮实体任务输入_v2.json')
    reg=np.asarray(b['common_frame']['R_original_CAD_from_math_body'])
    plan=read(WORK/'Plan.json')
    models=[]
    for task in plan:
        actual=WORK/(task['tag']+'.json')
        if not actual.exists():
            continue
        models.append(simplify(read(actual),task,reg,ref))
    if not models:
        print('No native pose JSON completed')
        return
    raw,sw=sweep()
    totals=[]
    pairs=[]
    motors=[]
    axis_rows=[]
    ground=[]
    parts=[]
    spherical=[]
    for v in models:
        common=dict(pose=v['id'],step=v['step'],category=v['category'],variant=v['variant'])
        g=v['ground']
        totals.append(dict(**common,all_interference_pairs=len(v['hits']),blocking_pairs=v['new_blocking_interferences'],
                       native_mass_kg=v['mass']['mass_kg'],center_of_mass_mm=v['mass']['CoM_mm'],
                       inertia_at_com_kg_m2=v['mass']['inertia_at_com_kg_m2'],
                       **{k.replace('.','_')+'_gap_mm':p['native_lowest_mm'] for k,p in g.items()}))
        pairs.extend(dict(**common,a=p['pair'][0],b=p['pair'][1],distance_mm=p.get('distance_mm'),
                    volume_mm3=p['volume_mm3'],nearest_A_xyz_mm=p.get('a_xyz_mm'),
                    nearest_B_xyz_mm=p.get('b_xyz_mm'),classification=p['classification'],
                    boolean_code=p.get('boolean_code'),intersection_pieces=p.get('intersection_pieces'))
                    for p in v['pairs'])
        motors.extend(dict(**common,**r) for r in v['actuators'])
        spherical.extend(dict(**common,**r) for r in v['native_spherical_outputs'])
        axis_rows.extend(dict(**common,role=k,**x) for k,x in v['axes'].items() if x)
        ground.extend(dict(**common,role=k,**x) for k,x in g.items())
        f=read(WORK/(v['id']+'.json'))
        for k,r in f['features'].items():
            mass=r['properties']
            if mass is not None:
                parts.append(dict(**common,role=k,mass_kg=mass['mass_kg'],volume_m3=mass['volume_m3'],
                       material=mass['material'] or None,center_local_mm=mass['CoM_mm'],
                       inertia_local_kg_m2=tensor(mass),mass_type='CAD geometry and selected density'))
    hashes=read(WORK/'SourcesBefore.json')
    changed=[path for path,digest in hashes.items() if hashlib.sha256(Path(path).read_bytes()).hexdigest()!=digest]
    assert not changed,changed
    status=dict(schema='paraxis.e5.native/1.0',zero_based=True,coordinate='+X forward, +Y left-to-right, +Z up, world',
             physical_bounds=dict(encoder_zero=None,mechanical_stop=None,software_limit=None,
                                  loaded_strength_or_fatigue=None,ground_friction_measured=None),
             source_sha256_verified=len(hashes),models=models,screened_native_pose_pool_count=len(plan),
             body_sweep_scope=[r['id'] for r in raw],full_native_scope=[r['id'] for r in models],
             same_geometry_disparate_contact_state=same_geometry(models,plan))
    component_data,status['archive_baseline_mass_check']=baseline_mass()
    write(OUT/'E5_结构化实体回读_v1.json',status)
    write(OUT/'E5_源CAD_SHA256.json',hashes)
    export_csv(OUT/'E5_姿态接地与质量汇总.csv',totals)
    export_csv(OUT/'E5_逐对净距最近点与交体.csv',pairs)
    export_csv(OUT/'E5_八主动角与轴线.csv',motors)
    export_csv(OUT/'E5_同帧球面输出原生读回.csv',spherical)
    export_csv(OUT/'E5_关节点轮心与方向.csv',axis_rows)
    export_csv(OUT/'E5_实体净空与数学差.csv',ground)
    export_csv(OUT/'E5_零件质量与惯性.csv',parts)
    export_csv(OUT/'E5_原骨架组件完整质量.csv',component_data)
    export_csv(OUT/'E5_原生本体扫掠.csv',sw)
    local=[]
    for local_file in sorted(WORK.glob('E5_F_*.json')):
        a=read(local_file)
        evidence=[]
        for role in ('axis_roll','axis_pitch'):
            if role in a['bodies']:
                f=next(t for t in a['bodies'][role]['faces'] if t['kind']=='cylinder')
                tr=a['bodies'][role]['transform']
                direction=np.asarray(tr[6:9])
                center=1000*np.asarray(tr[9:12])+18.*direction
                candidates=('roll_yoke','roll_pin','cross') if role=='axis_roll' else ('pitch_yoke','pitch_pin','cross')
                compatibility=[]
                for k in candidates:
                    if k not in a['bodies']:
                        continue
                    b=a['bodies'][k]
                    for radius in (3.,3.08):
                        proof=axis_read(b,center,direction,radius)
                        if proof is None:
                            continue
                        # The datum is the line; housing may not be symmetric
                        # about E or neutral along that line.
                        pos=np.asarray(proof['closest_axis_point_to_expected_center_mm'])
                        gap=np.linalg.norm(pos-center)
                        if gap<=.05 and proof['axis_error_deg']<=.05:
                            compatibility.append(dict(source_housing=k,radius_mm=radius,axis_error_deg=proof['axis_error_deg'],
                                                    center_line_residual_mm=float(gap),unit_axis=proof['unit_axis'],
                                                    point_on_line_mm=proof['cylinder_ref_mm']))
                evidence.append(dict(axis=role,center_mm=center.tolist(),unit_native_axis=direction.tolist(),
                          radius_mm=f['radius_mm'],source='native datum probe',native_cylinders=compatibility))
        a['axis_readback']=evidence
        intended={itempair(x,y) for x,y in (('pitch_yoke','sole'),('roll_yoke','CPE'),
                      ('reference_OC_lever','OC'),('reference_CE_lever','CPE'))}
        for v in a['pairs']:
            v['classification']=('待实现刚接占位' if itempair(*v['pair']) in intended
                                 else '运动交体' if v['volume_mm3']>VOLUME_EPS else '分离读数')
        local.append(a)
        view=WORK/(local_file.stem+'.bmp')
        if view.exists():
            Image.open(view).convert('RGB').save(OUT/(local_file.stem+'.png'),optimize=True)
    write(OUT/'E5_脚掌与参考支链原生测量.json',local)
    regress=[]
    former=read(OLD/'阶段C_实体复核_v1.json')
    for a in former['native_frames']:
        if a['step'] in (158,159,160,792,793,794,795,796):
            regress.append(dict(source_id=a['id'],source_file=a['filename'],old_category='phase C native',
                 step=a['step'],variant=a['variant'],pairs=a['pairs'],angles=a['active_readback_G2'],ground=a['ground_mm']))
    write(OUT/'E5_历史394回归证据索引.json',regress)
    observed=defaultdict(list)
    for w in raw:
        observed[w['sweep_scope']].append(w['id'])
    data=dict(
        scope={k:len(v) for k,v in observed.items()},
        native_poses=[dict(tag=r['id'],case=r['category'],step=r['step'],variant=r['variant'],
                           blocking_interferences=r['new_blocking_interferences']) for r in models],
        intended_math_model_ready=False,
        nominal_endpoints_use_requires='recompute with material wheel/sole and true reference transmission',
        hardware_stop_or_encoder_zero_verified=False,
        contact_load_models_remain_independent=True,
        test_case_scope=[f'E2 horizontals track explicit stage inputs; E3 spatial endpoint separate; archived B4 394 regression'],
        source_hashes_matched=len(hashes))
    for kind,pair,key in (('SweepTrack',('body_track','L.G2_L1'),'left_top_obstruction_boundary'),
                          ('SweepSegment',('L.sole','L.main_wheel'),'left_sole_main_wheel_collision_onset'),
                          ('SweepRight',('R.sole','R.main_wheel'),'right_sole_main_wheel_collision_onset')):
        values=[q for q in sw if q['sweep_scope']==kind and {q['a'],q['b']}==set(pair)]
        pos=[q for q in values if q['volume_mm3']>VOLUME_EPS]
        if pos:
            data[key]=dict(first_positive=pos[0],preceding=values[values.index(pos[0])-1] if values.index(pos[0])>0 else None)
    write(OUT/'E5_回传数学约束摘要.json',data)
    print(f'Native snapshots {len(models)}/{len(plan)}, selected body sweep {len(raw)}, preserved originals {len(hashes)}')
    for a in totals:
        print(a['pose'],a['blocking_pairs'],a['L_sole_gap_mm'],a['R_sole_gap_mm'])


if __name__=='__main__':
    main()
