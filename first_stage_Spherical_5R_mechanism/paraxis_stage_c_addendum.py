"""Prepare the Phase C briefing from existing results without opening CAD."""

import hashlib

import numpy as np

import paraxis_audit_cad as archive
import paraxis_stage_b_geometry as geometry
import paraxis_stage_b_handoff as handoff
import paraxis_stage_b_interface as stage_b


OUT=stage_b.OUT.parent/'第五轮_阶段C实体迭代'/'委派附件'


def brief_frame(row):
    height=float(row['height_mm'])
    pitch=float(row['pitch_deg'])
    legs=[]
    for i,name in enumerate('LR'):
        heading=np.array([float(row[f'q_{name}{g}']) for g in (1,2)])
        assert all(abs(float(row[f'theta_{name}{g}_deg'])-90.)<1.e-8 for g in (1,2))
        p=handoff.planar_view(geometry.BASE.row,(pitch,heading,height))['legs'][i]
        p.update(contact_mode=row[f'{name}_mode'],
                 foot_world_pitch_deg=float(row[f'{name}_foot_world_deg']),
                 lowest_foot_point_mm=float(row[f'{name}_clearance_mm']))
        p['contacts_N']={typ:[float(row[f'{name}{typ}_F{axis}_N']) for axis in 'xyz'] for typ in 'EWA'}
        legs.append(p)
    device_order=[f'{name}.{d}' for name in 'LR' for d in ('G1.J1','G1.J5','G2.J1','G2.J5')]
    devices=[]
    for i,name in enumerate(device_order,1):
        devices.append(dict(id=name,legacy_index=f'M{i}',reference_angle_deg=float(row[f'M{i}_angle_rel_deg']),
                            joint_torque_Nm=float(row[f'M{i}_Nm'])))
    return dict(step=int(row['step']),step_index_basis='zero-based',
                stage=row['stage'],height_mm=height,pitch_deg=pitch,
                min_loaded_sole_CoP_margin_mm=(float(row['loaded_sole_min_CoP_mm'])
                                              if row['loaded_sole_min_CoP_mm'] else None),
                legs=legs,actuators=devices)


def main():
    import json

    root=stage_b.OUT
    trace=root/'B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv'
    candidates=root/'B2_约束消融与候选评估.json'
    task=root/'B5_SolidWorks第二轮任务书_待批准.md'
    interface=root/'B5_第二轮实体任务输入_v2.json'
    original=archive.read(trace)
    frames=[brief_frame(original[i]) for i in (158,159,160,793,794,795,1089)]
    phi=lambda r:max(abs(float(r[f'M{i}_angle_rel_deg'])) for i in range(1,9))
    torque=lambda r:max(abs(float(r[f'M{i}_Nm'])) for i in range(1,9))
    a=max(torque(r) for r in original)
    b=max(phi(r) for r in original)
    assert abs(torque(original[159])-a)<1.e-9
    assert abs(phi(original[793])-b)<1.e-9 and abs(phi(original[794])-b)<1.e-9
    catalogue=stage_b.read(candidates)
    nominated={r['id']:r['results_3D']['15kg'] for r in catalogue['compared'] if r['id'] in ('N0372','H4008')}
    compared={}
    for key,value in nominated.items():
        compared[key]=dict(peak_joint_Nm=value['peak_Nm'],signed_contact_roll_about_E_Nm=value['external_M_E_Nm'][0],
                           absolute_contact_roll_about_E_Nm=abs(value['external_M_E_Nm'][0]),
                           max_abs_relative_angle_deg=float(np.max(abs(np.array(value['actuator_relative_deg'])))),
                           CoP_relative_E_mm=value['CoP_rel_mm'])
    claim=100.*(1-compared['H4008']['peak_joint_Nm']/compared['N0372']['peak_joint_Nm'])
    payload=dict(schema='paraxis.phase-c-review-addendum/1.0',artifact_scope='prepared briefing only',
                 units=dict(length='mm',angle='degree',force='N',torque='N m'),
                 sources={p.name:dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                           for p in (trace,candidates,task,interface)},
                 N0372_C2_critical_frames=frames,
                 peak_joint_torque_Nm=a,peak_relative_active_angle_deg=b,math_margin_to_40_deg=40.-b,
                 H4008_comparison=dict(mass_kg=15.,ideal_sole=True,CoP_inset_mm=5.,
                                       lower_peak_electric_joint_torque_percent=claim,
                                       data=compared,
                                       evaluation='single-foot endpoint, no real ankle or continuous contact validation'),
                 original_tasks_unchanged=True)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/'阶段C_关键工况补充_v1.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2,
                                    allow_nan=False,default=lambda a:a.tolist()),'utf-8')
    print('critical frames', [a['step'] for a in frames], 'H4008 reduction percent', round(claim,4), flush=True)


if __name__=='__main__':
    main()
