"""Verify the delivered native assembly repeatability and package dependencies."""

import re
import zipfile
from pathlib import Path

import numpy as np

from paraxis_stage_e_native import OUT, WORK, read, write


def main():
    report=read(OUT/'E5_结构化实体回读_v1.json')
    notes=read(OUT/'E5_回传数学约束摘要.json')
    study=report['models']
    local=read(OUT/'E5_脚掌与参考支链原生测量.json')
    primary={r['step']:r for r in study if r['category']=='E2_horizontal' and r['variant']=='current'}
    assert {100,213,214,232,233,244,253,254,255,264,295,336,377,393} <= primary.keys()
    assert {r['id'] for r in study if r['category']!='E2_horizontal'} >= {
        'E5_R_0794','E5_S_common_free_C2_080','E5_S_ideal_080'}
    expected={'SweepTrack':65,'SweepUpper':23,'SweepSegment':43,'SweepRight':99,
              'SweepRegress':8,'SweepHorizontalUpper':394,'SweepAnkle':234}
    assert notes['scope']==expected
    assert len(local)==8
    assert notes['left_top_obstruction_boundary']['first_positive']['id']=='E5_T_+39.6'
    assert notes['left_sole_main_wheel_collision_onset']['first_positive']['id']=='E5_H_233'
    assert notes['right_sole_main_wheel_collision_onset']['first_positive']['id']=='E5_H_356'
    motor=max(abs(m['relative_readback_error_deg']) for r in study for m in r['actuators']
              if m['relative_readback_error_deg'] is not None)
    centers=max(a['center_or_line_error_mm'] for r in study for a in r['axes'].values() if a is not None)
    axes=max(a['axis_error_deg'] for r in study for a in r['axes'].values() if a is not None)
    contact=max(abs(a['difference_mm']) for r in study for a in r['ground'].values() if a['difference_mm'] is not None)
    assert motor<=.05 and centers<=.05 and axes<=.05 and contact<=.1
    p254=[m['native_rel_deg'] for m in primary[254]['actuators'][:4]]
    assert np.allclose(p254,[39.9088674972,39.9088674972,39.8822941133,39.8822941133],atol=1e-7)
    end=primary[393]['ground']
    assert all(abs(end[f'{s}.{r}']['native_lowest_mm'])<.1 for s in 'LR' for r in ('main_wheel','aux_tire'))
    assert all(abs(end[f'{s}.sole']['native_lowest_mm']-44.2413152234)<.1 for s in 'LR')
    reference=set()
    for r in study+local:
        for file in r.get('references',r.get('refs',[])):
            p=Path(file)
            assert p.is_file() and p.parent.resolve()==(OUT/'Parts').resolve(),file
            reference.add(p.relative_to(OUT).as_posix())
    titles=(OUT/'第三轮SolidWorks实体边界报告.md').read_text('utf-8')
    links=[f for f in re.findall(r'\]\(([^)]+)\)',titles) if not f.startswith('https://')]
    assert all((OUT/f).is_file() for f in links)
    packed=OUT/'Paraxis_E5_SolidWorks第三轮原生研究包.zip'
    with zipfile.ZipFile(packed) as f:
        assert f.testzip() is None
        assert reference <= set(f.namelist())
    v=dict(schema='paraxis.e5.delivery_audit/1',native_full_snapshots=len(study),
           native_local_foot_snapshots=len(local),sweep_cases=expected,
           source_hashes=report['source_sha256_verified'],reference_parts=len(reference),
           max_center_or_axis_line_residual_mm=centers,max_axis_angular_residual_deg=axes,
           max_ground_residual_mm=contact,max_actuator_angular_residual_deg=motor,
           reports_links=len(links),zip_integrity_pass=True,
           physical_operating_validation_pass=None)
    write(OUT/'E5_交付验收记录.json',v)
    print(v)


if __name__=='__main__':
    main()
