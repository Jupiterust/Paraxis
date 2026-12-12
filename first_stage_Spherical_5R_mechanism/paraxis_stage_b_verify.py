"""Independent integrity and deliverable checks before the Phase B review."""

import csv
import platform
import re

import numpy as np
import scipy

from paraxis_stage_b_interface import OUT, read, write


def main():
    cad=read(OUT/'B1_Paraxis姿态接口_v2.json')
    hist=read(OUT/'B2_约束消融与候选评估.json')
    ankle=read(OUT/'B3_空间踝与Roll力矩.json')
    replay=read(OUT/'B4_固定路径回归.json')['planar']
    handoff=read(OUT/'B5_第二轮实体任务输入_v2.json')
    hashes=read(OUT/'B5_历史文件完整性复核.json')
    assert handoff['state']=='draft_for_review_unassigned'
    assert len(cad['poses'])==7 and len(handoff['candidate_C2_contact_and_collision_frames'])==6
    assert hist['counts']['all']['distinct_endpoint_branches']==5300
    assert hist['counts']['all']['mechanism_parameters']==4414
    assert hashes['checked']==177 and hashes['all_match']
    assert all(v is None for a in cad['hardware_per_leg'].values() for x in a.values() for v in x.values())
    for name,frames in [('397mm_original',554),('394mm_C1_cubic',1090),('394mm_C2_quintic_width_1.25',1090),
                        ('450_插入定姿加载后联合',214)]:
        r=replay[name]
        assert r['status']=='pass' and r['frames']==frames and r['joint_peak']<=11.16
    for name,expected in [('24Nm',24.018046531344226),('22Nm',22.116894765621264)]:
        ideal=ankle[name]['ideal_level']['legacy_3mm_joint']
        assert ideal['passed'] and ideal['frames']==161
        assert abs(ideal['peak_Nm']-expected)<1.e-8
        assert all(not r.get('local_replan',{}).get('continuation',{}).get('continuous_force',False)
                   for r in ankle[name].values())
    for a in ('394mm_C1_cubic','394mm_C2_quintic_width_1.25','397mm_original'):
        np.testing.assert_allclose(replay[a]['last_clearance_mm'],[39.,39.],atol=1.e-8)
        assert min(replay[a]['last_main_aux_normal_N'][1::2])>=10.
    original_key='394_C2_quintic_width_1.25'
    with (OUT/f'B4_{original_key}_有限宽平面逐帧.csv').open(encoding='utf-8-sig',newline='') as handle:
        r=list(csv.DictReader(handle))
    force=np.array([[float(x[f'{leg}{k}_F{axis}_N']) for leg in 'LR' for k in 'EWA' for axis in 'xyz']
                    for x in r]).reshape(-1,6,3)
    norm=np.max(np.abs(force.sum(axis=1)-[0.,0.,147.15]))
    step=np.max(np.abs(np.diff(force,axis=0)))
    assert norm<1.e-8 and step<2.500001
    links=0
    for p in OUT.glob('*.md'):
        rel=[x for x in re.findall(r'\]\(([^)]+)\)',p.read_text('utf8')) if not x.startswith('http')]
        assert all((p.parent/x.split('#')[0]).is_file() for x in rel)
        links+=len(rel)
    write('阶段B_回归验收记录.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
      parsed_documents=3,checked_relative_links=links,source_files_sha256_verified=hashes['checked'],
      force_vector_max_residual_N=norm,force_component_max_neighbor_diff_N=step,gates='Phase A and stage B archived scenarios matched'))
    print('Phase B checks passed',links,round(norm,10),step)


if __name__=='__main__':
    main()
