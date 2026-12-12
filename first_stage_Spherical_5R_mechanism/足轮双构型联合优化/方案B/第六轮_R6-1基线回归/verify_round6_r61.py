"""Independent output checks and one archived preload control for R6-1."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from paraxis_round6_r61 import (ANCHORS, ARCHIVE, LOCK, OLD, add_native_roll, d, final, foot,
                                framed_matrix_metrics, level, save_csv, save_json)


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def check_indices(base):
    rows = read_rows(base/'history'/'历史候选三级索引.csv')
    counts = {k: len({r[k] for r in rows}) for k in ('geometry_id', 'layout_id', 'branch_id')}
    assert counts == {'geometry_id': 4414, 'layout_id': 5300, 'branch_id': 5300}
    g = read_rows(base/'history'/'历史候选_机构.csv')
    l = read_rows(base/'history'/'历史候选_轮组布局.csv')
    assert {r['geometry_id'] for r in g} == {r['geometry_id'] for r in rows}
    assert {(r['layout_id'], r['geometry_id']) for r in l} == {(r['layout_id'], r['geometry_id']) for r in rows}
    return counts


def check_split(base):
    old = json.loads((OLD/'最终数学回读汇总.json').read_text(encoding='utf-8'))
    result = {}
    for label in ('group', 'band_and_roll', 'band_roll_lateral'):
        name = f'分带连续性_554_{label}.csv'
        a = read_rows(base/'paths'/name)
        b = read_rows(OLD/name)
        assert len(a) == len(b) == 554
        groups = [f'{side}{part}_z_N' for side in 'LR' for part in 'EWA']
        bands = [f'{side}_{tread}_z_N' for side in 'LR' for tread in ('minus','plus')]
        rolls = ['L_roll_Nm','R_roll_Nm']
        raw = lambda rows, keys: np.array([[float(r[k]) for k in keys] for r in rows])
        F = raw(a, groups)
        saved = next(r for r in old['split_continuity'] if r.get('file') == name)
        peak = max(float(r['peak_motor_Nm']) for r in a)
        dn = np.max(abs(np.diff(raw(a, bands), axis=0)))
        dm = np.max(abs(np.diff(raw(a, rolls), axis=0)))
        max_vertical_error = np.max(abs(np.sum(F,axis=1) - 147.15))
        archived_difference = max(abs(peak - saved['joint_peak']),
                                  abs(dn - saved['band_normal_delta_N']),
                                  abs(dm - saved['roll_delta_Nm']))
        assert max_vertical_error < 1.e-7 and archived_difference < 1.e-7
        assert min(F[-1,[2,5]]) >= 10. - 1.e-8
        result[label] = dict(archived_difference=archived_difference,
                             vertical_balance_error_N=max_vertical_error,
                             max_band_delta_N=dn, max_A_roll_delta_Nm=dm, peak_motor_Nm=peak,
                             final_normal_N={key: F[-1,i] for i,key in enumerate(groups)})
    return result


def archived_pitch_preload(out):
    from dataclasses import replace

    seq, sole, cx, laws = final.source_path(41)
    reference, _ = foot.reference(seq[254]['config'], laws)
    right = laws[1]
    target = 4.746
    rest = right.rest + (target - (right.stiffness*(reference[1]+right.rest) -
                                 foot.FOOT_MASS*foot.m.G*cx))/right.stiffness
    preload = laws[0], replace(right, rest=rest)
    anchors = final.read_json(ANCHORS)
    data = {k: [] for k in ('pitch_only','common_roll_point','offset_roll_point')}
    rows = []
    for i in range(233,256):
        record = seq[i]
        m = level.matrix(record, sole, cx, preload, mu=.45, edge=.005)
        assert m is not None
        for name, matrices in data.items():
            work = m if name=='pitch_only' else add_native_roll(m, record, name, i, anchors, cx)
            matrices.append(work)
            solver = final.e5.solve(work)
            summary = framed_matrix_metrics(work, solver, tuple(range(len(m['b']),len(work['b']))))
            deficit = {}
            if name!='pitch_only' and not solver.success:
                roll = work['eq'][-1]
                goal = work['b'][-1]
                low = final.e5.solve(m, c=roll)
                high = final.e5.solve(m, c=-roll)
                if low.success and high.success:
                    deficit['roll_balance_missing_Nm'] = max(0., low.fun-goal, goal+high.fun)
                    deficit['roll_wrench_min_Nm'] = low.fun
                    deficit['roll_wrench_max_Nm'] = -high.fun
                    deficit['gravity_equilibrium_target_Nm'] = goal
            rows.append(dict(step=i, configuration=name, status=solver.status, **summary, **deficit))
    save_csv(out, '归档4p746预紧对照_233至255帧.csv', rows)
    result = {}
    for name, mats in data.items():
        fit, offsets = level.joint.couple(mats, 2.5, 2.5)
        status = [r for r in rows if r['configuration']==name]
        deficits = [(r['roll_balance_missing_Nm'],r['step']) for r in status if 'roll_balance_missing_Nm' in r]
        result[name] = dict(pointwise_pass=sum(r['status']==0 for r in status),
                            first_force_fail=next((r['step'] for r in status if r['status']!=0),None),
                            coupled_solver_status=fit.status)
        if deficits:
            result[name]['max_missing_Roll_Nm_and_step'] = list(max(deficits))
        if fit.success:
            result[name]['coupled_peak_Nm'] = max(abs(
                -(m['m_motor'] @ fit.x[offsets[i]:offsets[i+1]]+m['g_motor'])).max()
                for i,m in enumerate(mats))
    return result


def main(base):
    out = base/'verification'
    out.mkdir()
    cfg = json.loads(LOCK.read_text(encoding='utf-8'))
    assert cfg['contact']['baseline_mu'] == final.MU and cfg['contact']['CoP_inset_mm'] == 1000.*final.EDGE
    assert cfg['model_mass']['total_kg'] == foot.MASS and cfg['execution']['continuous_hold_ref_Nm'] == final.CAP
    dsn = d.DESIGN
    weights = dsn.lengths * np.array([.52,.52,.40,.48])
    results = dict(history=check_indices(base), split=check_split(base), fixed_N0372=dict(
        raw_row=dsn.row, rod_in_metres=dsn.lengths, rod_mass_each_kg=weights,
        CP_m=dsn.lengths[2]*dsn.row[4], PE_m=dsn.lengths[2]*(1-dsn.row[4]),
        wheel_radius_m=dsn.radius,caster_radius_m=dsn.aux_radius,caster_local_m=dsn.caster_offset,
        track_m=foot.m.TRACK,
        remaining_body_mass_kg=15.-6.24-2.*(sum(weights)+1.41),
        remaining_body_cg_m=[0.,0.,.075]))
    results['preload_control_archived'] = archived_pitch_preload(out)
    save_json(out,'独立检查汇总及N0372配置.json', results)
    print(json.dumps(results['preload_control_archived'],ensure_ascii=False))


if __name__=='__main__':
    main(Path(sys.argv[1]).resolve())