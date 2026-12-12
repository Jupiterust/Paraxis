"""Check Phase E deliverables and source provenance without editing earlier files."""

import re
from pathlib import Path

import numpy as np

from paraxis_stage_e_common import OUT, STAGE_B, STAGE_D, read_json, read_table, signature, write_json


def verify_switch(name, samples, split=False):
    frames = read_table(OUT/name)
    assert len(frames)==samples and [int(f['step']) for f in frames]==list(range(samples))
    assert float(frames[0]['height_mm'])==800. and abs(float(frames[-1]['height_mm'])-450.)<1.e-8
    assert max(abs(float(r['pitch_deg'])) for r in frames)<1.e-10
    for leg in 'LR':
        assert abs(float(frames[-1][f'{leg}_clearance_mm'])-44.241315223357375)<1.e-7
        assert np.ptp([float(row[f'{leg}_E_x_mm']) for row in frames if 'E' in row[f'{leg}_mode']])<1.e-8
    prefix='split_' if split else ''
    rows=np.array([[float(r[f'{prefix}{leg}{part}_F{axis}_N']) for leg in 'LR'
                    for part in 'EWA' for axis in 'xyz'] for r in frames]).reshape(samples,6,3)
    error=float(abs(rows.sum(1)-[0.,0.,147.15]).max())
    delta=float(abs(np.diff(rows,axis=0)).max())
    peak=max(abs(float(r[f'{prefix}M{i}_Nm'])) for r in frames for i in range(1,9))
    assert error<1.e-7 and delta<=2.5000001 and peak<11.16
    assert np.min(rows[:,:,2])>=-1.e-7
    return dict(file=name,samples=samples,split=split,force_balance_residual_N=error,maximum_sample_force_change_N=delta,peak_Nm=peak)


def main():
    links=0
    for report in OUT.glob('*.md'):
        paths=re.findall(r'\]\(([^)]+)\)',report.read_text(encoding='utf-8'))
        assert all((report.parent/p).is_file() for p in paths if p!='阶段E_验收记录.json'),report
        links+=len(paths)
    space=read_json(OUT/'E4_E5_关键姿态与扫掠索引_v1.json')
    for x in space['source_archives']:
        assert signature(Path(x['path']))==x['sha256'],x['study']
    hashes=read_table(STAGE_D/'阶段D_历史文件保护.csv')
    for h in hashes:
        assert signature(Path(h['path']))==h['current'],h['path']
    stage_b=read_json(STAGE_B/'B5_历史文件完整性复核.json')
    assert stage_b['all_match']
    old13=read_json(OUT/'阶段D_方案13_索引勘误.json')
    assert signature(Path(old13['original_trace']))==old13['original_trace_sha256']
    corrected=read_table(OUT/old13['corrected_geometry_trace'])
    assert len(corrected)==1090 and [int(r['step']) for r in corrected if r['rejecting_contact_geometry_sample']=='True']==[349]
    assert float(corrected[159]['height_mm'])==389.
    results=[verify_switch('E2_45_level_0_41_逐帧.csv',394),verify_switch('E2_45_level_0_41_逐帧.csv',394,True),
             verify_switch('E2_加密复核_81_mu0.50_CoP3mm.csv',554,True),
             verify_switch('E2_加密复核_41_mu0.45_CoP5mm.csv',394)]
    forward=read_table(OUT/'E2_45_level_0_41_逐帧.csv')
    reverse=read_table(OUT/'E2_水平分支准静态逆序.csv')
    assert len(reverse)==len(forward)
    for i,(old,new) in enumerate(zip(reversed(forward),reverse)):
        assert int(new['step'])==i and new['source_forward_step']==old['step']
        assert all(v==new[key] for key,v in old.items() if key!='step')
    level=read_json(OUT/'E2_水平分支扩窗.json')
    assert level['historical_terminal_replay']['windows']['40']['status']=='window'
    for q in level['full_replay']:
        assert q['peak_angle_deg']<45. and q['passive_C2_recheck_on_same_locus']['passive_force_fail']==25
    joined=read_json(OUT/'E3_嵌套角窗保持与接续.json')
    short=[q['best_short_transfer'] for q in joined if q.get('best_short_transfer')]
    assert len(short)==5
    assert all(not q['transfer']['continuous_reference'] for q in short)
    assert len(space['representative_poses'])==70
    assert len(read_table(OUT/'E4_两组θϕ真实组合扫掠序列.csv'))==21780
    write_json('阶段E_验收记录.json',dict(checked_local_report_links=links,phase_D_existing_digests_checked=len(hashes),
       phase_D_two_working_assemblies_preexistently_differ_from_phase_C_archive=True,
       phase_D_13_corrected_by_separate_geometry_trace=True, verified_switches=results,cad_updates=0,
       verified_reverse_samples=len(reverse),
       machine_pose_count=len(space['representative_poses']),stage_E_artifacts='isolated results, no prior geometry file written'))
    print('Verified Phase E reports, source digests, and four sampled force replays.')


if __name__=='__main__':
    main()
