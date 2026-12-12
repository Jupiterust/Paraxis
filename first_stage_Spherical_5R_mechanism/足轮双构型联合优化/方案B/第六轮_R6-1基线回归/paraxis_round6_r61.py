"""Read-only historical replay for Paraxis R6-1. Writes to a new results directory."""
import argparse
import csv
import hashlib
import json
import platform
import sys
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

import paraxis_round5_final as final
import paraxis_stage_b_candidates as history
import paraxis_stage_d_common as d
import paraxis_stage_e_ankle as ankle
import paraxis_stage_e_level as level
import paraxis_staged_foot as foot

ARCHIVE = final.OUT.parent
B = level.STAGE_B
E = final.OUT
OLD = E / '第五轮最终数学回读'
C2_SOURCE = history.old.OUT / '394mm_C2_quintic_width_1.25_联合逐帧.csv'
LEVEL_SOURCE = E / 'E2_45_level_0_41_逐帧.csv'
LEVEL_DENSE = E / 'E2_加密复核_81_mu0.50_CoP3mm.csv'
WINDOW_SOURCE = E / 'E3_嵌套角窗保持与接续.json'
HISTORY_SOURCE = history.archive.OUT / '第一轮±40历史分支端点约束逐行.csv'
HISTORY_SCORE = B / 'B2_历史候选分级总表.csv'
ANCHORS = final.CAD / 'E5_脚掌轴序与OC_CE安装候选.json'
LOCK = Path(__file__).with_name('R6-1_统一验收配置.json')


def value_json(obj):
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(type(obj).__name__)


def save_json(out, name, data):
    (out / name).write_text(json.dumps(data, ensure_ascii=False, indent=2, default=value_json,
                                      allow_nan=False) + '\n', encoding='utf-8')


def save_csv(out, name, rows):
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with (out / name).open('w', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def identify(table, key, prefix):
    return table.setdefault(key, f'{prefix}{len(table) + 1:04}')


def historical_pool(out):
    tables = [{}, {}, {}]
    ids = []
    scores = final.read_table(HISTORY_SCORE)
    old_r1_rows = [(i + 2, r) for i, r in enumerate(final.read_table(HISTORY_SOURCE))
                   if r['mainwheel_DP'] == 'True' and sum(r[n] == 'True'
                       for n in history.archive.NAMES + history.archive.NONPROJ) == 1]
    restored = history.archived()
    for source, batch in restored.items():
        for index, row in enumerate(batch):
            keys = history.keys(row)
            gid, lid, bid = [identify(t, v, p) for t, v, p in zip(tables, keys, 'GLB')]
            old = scores[len(ids)]
            reconstructed = [row[0], row[1], row[2], row[3], row[4], row[5] * 2.,
                             row[6], row[7], row[9], row[13], row[14]]
            fields = ['OC_mm', 'OD_mm', 'stand_phi1_deg', 'stand_phi2_deg', 'cp_ce',
                      'wheel_diameter_mm', 'wheel_ratio', 'wheel_height_mm', 'body_pitch_deg',
                      'final_phi1_deg', 'final_phi2_deg']
            assert old['source'] == source, (source, index)
            np.testing.assert_allclose(reconstructed, [float(old[key]) for key in fields], atol=1.e-8, rtol=0.)
            ids.append(dict(geometry_id=gid, layout_id=lid, branch_id=bid,
                            source_batch=source, reconstructed_batch_index_zero_based=index,
                            r1_csv_line=old_r1_rows[index][0] if source == 'R1' else '',
                            stage_b_csv_line=len(ids) + 2, original_rejection='mainwheel_DP_only',
                            mechanical_state='3d_review_required', caster_long_mm=row[10],
                            caster_radius_mm=row[11], caster_normal_mm=row[12],
                            endpoint_CPE_deg=row[8], original_window_deg=row[15], **old))
    counts = [len(t) for t in tables]
    assert counts == [4414, 5300, 5300] and len(ids) == len(scores) == 5300
    save_csv(out, '历史候选三级索引.csv', ids)
    for label, names in [
        ('机构', ['geometry_id', 'OC_mm', 'OD_mm', 'CP_mm', 'PE_mm', 'CE_mm', 'DP_mm', 'cp_ce',
                  'stand_phi1_deg', 'stand_phi2_deg']),
        ('轮组布局', ['layout_id', 'geometry_id', 'wheel_diameter_mm', 'wheel_ratio',
                   'caster_long_mm', 'caster_radius_mm', 'caster_normal_mm']),
    ]:
        values = {item[names[0]]: {f: item[f] for f in names} for item in ids}
        save_csv(out, f'历史候选_{label}.csv', list(values.values()))
    ground = history.ground_counter()
    return dict(source_counts=Counter(x['source_batch'] for x in ids), unique=counts, rows=len(ids),
                archived_samples_only=True, prior_gait_pass=sum(x['gait_pass'] == 'True' for x in ids),
                ground_proxy=ground, seed_for_historical_reconstruction=649)


def compare_trace(actual, stored):
    assert len(actual) == len(stored) and all(int(a['step']) == int(b['step'])
                                            for a, b in zip(actual, stored))
    axes = [f'M{i}_Nm' for i in range(1, 9)]
    expected = np.array([[float(r[k]) for k in axes] for r in stored])
    found = np.array([[float(r[k]) for k in axes] for r in actual])
    ep = np.unravel_index(abs(expected).argmax(), expected.shape)
    fp = np.unravel_index(abs(found).argmax(), found.shape)
    return dict(frames=len(actual), expected_peak_Nm=abs(expected).max(),
                replay_peak_Nm=abs(found).max(), expected_frame_and_motor=[ep[0], ep[1]+1],
                replay_frame_and_motor=[fp[0], fp[1]+1], peak_difference_Nm=abs(found).max()-abs(expected).max(),
                max_same_channel_difference_Nm=abs(expected-found).max(),
                max_height_difference_mm=max(abs(float(a['height_mm'])-float(b['height_mm']))
                                             for a,b in zip(actual, stored)))


def historical_and_planar(out):
    _, records, sole, cx = d.baseline()
    solved, trace = level.joint.solve(records, sole, cx, mu=.45, edge=.005)
    old394 = final.read_table(C2_SOURCE)
    assert solved['status'] == 'pass'
    diff394 = compare_trace(trace, old394)
    save_csv(out, '旧模型_394_C2_逐帧.csv', trace)
    base, choices, sole, cx, angle, landing, laws = final.e5.path_data()
    horizontal, replay, source = level.replay_full(base, choices, sole, cx, angle, landing, 41, .039, 45.)
    assert horizontal['status'] == 'complete_sampled'
    old450 = final.read_table(LEVEL_SOURCE)
    diff450 = compare_trace(replay, old450)
    save_csv(out, '旧模型_450_理想水平_逐帧.csv', replay)

    with patch.object(final, 'TARGET', out):
        dense, _, _, _ = final.source_path(81)
        shape = {'394_samples': final.foot_geometry(old450), '554_samples': final.foot_geometry(
            final.read_table(LEVEL_DENSE), grid=False)}
        split = final.split_continuity(dense, sole, cx)
        strict_ideal = final.foot_load_replay(source, sole, cx)
        pressure = final.contact_region()
    # The left and right foot reference laws are those archived at the 438 mm seam.
    anchors = final.read_json(ANCHORS)
    passive = passive_planar(source, sole, cx, laws, anchors, out)
    return dict(archived_394=dict(solved, **diff394), archived_450=dict(horizontal, **diff450),
                slots=shape, surface_pressure=pressure, unified_450_ideal_foot=strict_ideal,
                unified_450_split=split, unified_450_C2=passive)


def framed_matrix_metrics(matrix, fit, foot_axes=()):
    if not fit.success:
        return {}
    motors = -(matrix['m_motor'] @ fit.x + matrix['g_motor'])
    residual = matrix['eq'] @ fit.x - matrix['b']
    data = dict(peak_Nm=float(max(abs(motors))), peak_excess_11p16_Nm=max(0., float(max(abs(motors)))-11.16),
                balance_force_residual_N=max(abs(residual[:3])), balance_moment_residual_Nm=max(abs(residual[3:6])),
                mechanical_axis_residual_Nm=(max(abs(residual[list(foot_axes)])) if foot_axes else None))
    data.update({f'M{j}_Nm': v for j, v in enumerate(motors, 1)})
    for side, leg in enumerate('LR'):
        values = matrix['force'][side] @ fit.x
        for k, part in enumerate('EWA'):
            data.update({f'{leg}{part}_F{axis}_N': values[k, a] for a, axis in enumerate('xyz')})
    return data


def add_native_roll(m, record, shape, step, anchors, cx):
    extra, rhs = [], []
    for side, leg in enumerate('LR'):
        if 'E' not in record['mode'][side]:
            continue
        datum = anchors[f'{step}.{leg}']
        axis = np.asarray(datum['roll_axis'])
        offset = (np.asarray(datum[shape]) - datum['E']) / 1000.
        axis_row = np.zeros(len(m['bounds']))
        for j, (which, part, xy) in enumerate(m['contact_blocks']):
            if side == which and part == 0:
                lever = np.r_[xy, -record['h']] - record['config']['xyz'][side, 3] - offset
                axis_row[3*j:3*j+3] = axis @ np.cross(lever, np.eye(3)).T
        rhs.append(-axis @ np.cross([cx, 0., -.025] - offset, [0., 0., -foot.FOOT_MASS*foot.m.G]))
        extra.append(axis_row)
    return dict(m, eq=np.vstack([m['eq'], *extra]), b=np.r_[m['b'], rhs])


def passive_planar(source, sole, cx, laws, anchors, out):
    rows = []
    for i, record in enumerate(source):
        start = dict(step=i, stage=record['tag'], L_mode=record['mode'][0], R_mode=record['mode'][1],
                     height_mm=record['h'] * 1000., geometry='fixed_450_ideal_path')
        m = level.matrix(record, sole, cx, laws, mu=.45, edge=.005)
        if m is None:
            rows.append(dict(start, configuration='C2_planar', status='geometry_or_stow'))
            continue
        base_fit = final.e5.solve(m)
        rows.append(dict(start, configuration='C2_planar', status='pass' if base_fit.success else 'force',
                         solver_status=base_fit.status, **framed_matrix_metrics(
                             m, base_fit, tuple(range(6, 6 + sum('E' in v for v in record['mode']))))))
        if not all(f'{i}.{j}' in anchors for j in 'LR') or not any('E' in v for v in record['mode']):
            continue
        for shape in ('common_roll_point', 'offset_roll_point'):
            k = add_native_roll(m, record, shape, i, anchors, cx)
            fit = final.e5.solve(k)
            diff = {}
            if not fit.success and base_fit.success:
                # Bound the first unsupported Roll moment while preserving all original Pitch,
                # effort and contact equations. Where both legs are planted this is per axis.
                for j, goal in enumerate(k['b'][len(m['b']):]):
                    a = k['eq'][len(m['b'])+j]
                    low = final.e5.solve(m, c=a)
                    high = final.e5.solve(m, c=-a)
                    if low.success and high.success:
                        diff[f'roll_axis_{j+1}_unavoidable_min_residual_Nm'] = max(
                            0., low.fun-goal, goal+high.fun)
            rows.append(dict(start, configuration=shape, status='pass' if fit.success else 'force',
                             solver_status=fit.status, **diff, **framed_matrix_metrics(
                                 k, fit, tuple(range(len(m['b']),len(k['b']))))))
    save_csv(out, '统一模型_450_C2固定路径与原生Roll轴逐帧.csv', rows)
    return {name: dict(Counter(x['status'] for x in rows if x['configuration']==name))
            for name in ('C2_planar','common_roll_point','offset_roll_point')}


def redo_transfer(choice, laws, neutral, mu, cap):
    # Reuse E3 true axes, gravity and reference reactions. Change only the
    # support-construction friction and optional cap in the unified cases.
    original = ankle.support.support
    def configurable_support(*args, **options):
        options['mu'] = mu
        matrix = original(*args, **options)
        if cap != ankle.SHORT:
            matrix['bounds'][-1] = (0., cap)
        return matrix

    snapshots = []
    original_matrix = ankle.transfer_matrix
    def collect(*args, **kwargs):
        mat, meta = original_matrix(*args, **kwargs)
        snapshots.append(mat)
        return mat, meta

    with patch.object(ankle.support, 'support', configurable_support), patch.object(ankle, 'transfer_matrix', collect):
        result, series = ankle.local_transfer(choice, laws, neutral)

    per_frame = iter(snapshots)
    for row in series:
        row['mu'] = mu
        row['CoP_inset_mm'] = 5.0
        row['applied_limit_Nm'] = cap
        if row['status'] not in ('force_pass','force_fail'):
            continue
        mat = next(per_frame)
        fit = final.e5.solve(mat)
        row.update(framed_matrix_metrics(mat, fit))
        if fit.success and choice['topology'] != 'ideal':
            row['passive_axis_residual_Nm'] = float(max(
                0., max((mat['ub'][-8:] @ fit.x - mat['u'][-8:]) + ankle.prev.PASSIVE_TOL)))
    result['pointwise_peak_Nm'] = max((r['peak_Nm'] for r in series if 'peak_Nm' in r), default=None)
    result['coupled_peak_Nm'] = max((r['coupled_peak_Nm'] for r in series if 'coupled_peak_Nm' in r), default=None)
    result['failure_counts'] = dict(Counter(r['status'] for r in series))
    result['last_pass_frame'] = max((r['step'] for r in series if r['status']=='force_pass'), default=None)
    result['first_fail_frame'] = next((r['step'] for r in series if r['status']!='force_pass'), None)
    return result, series


def spatial(out):
    saved = final.read_json(WINDOW_SOURCE)
    laws, neutral = ankle.references()
    products = {}
    e3 = final.read_json(E / 'E3_空间脚掌扩窗对照.json')
    for topology in ('ideal', 'common_free_C2', 'offset14_elastic_CE'):
        data = next(x for x in saved if x['topology'] == topology and x['window'] == 50
                    and x['theta_half'] == (5 if topology == 'offset14_elastic_CE' else 10))
        best = data.get('best_short_transfer') or data.get('best_endpoint')
        if best:
            choice = dict(best['endpoint'])
            seed_id = best['selection_id']
            archived_passing_endpoint = True
        else:
            trial = next(x for x in e3['summaries'] if x['topology'] == topology
                         and x['window'] == data['window'] and x['theta_half'] == data['theta_half'])
            choice = dict(trial['closest_failure'])
            seed_id = 'archived_closest_failing_endpoint'
            archived_passing_endpoint = False
        choice.update(active_window_deg=data['window'], theta_half_window_deg=data['theta_half'])
        kind, law = ankle.TOPOLOGIES[topology]
        pose = ankle.prev.state(np.asarray(choice['pose']), kind)
        rhs, reaction = ankle.contact_model(kind, law, laws, neutral, pose)
        peak = max(abs(pose[5] - reaction))
        record = dict(archived_passing_endpoint=archived_passing_endpoint,
                      expected_peak_Nm=choice['metrics']['peak_joint_with_reference_Nm'],
                      recomputed_peak_Nm=peak, roll_pitch_balance_Nm=(pose[4][:,:2] - rhs if law else None),
                      minimum_geometry_margin_normalized=min(ankle.geometry_constraints(
                          pose, kind, data['window'], data['theta_half'])),
                      closed_at_sole_residual_mm=1000.*pose[6],
                      axis_torques_Nm=pose[5]-reaction)
        products[topology] = {'endpoint': record}
        for name, mu, cap in [('old', .50, 30.47), ('unified_short', .45, 30.47), ('unified_hold', .45, 11.16)]:
            summary, frames = redo_transfer(choice, laws, neutral, mu, cap)
            summary.update(mu=mu, applied_limit_Nm=cap, seed_id=seed_id, cop_inset_mm=5.,
                           terminal_point_peak_Nm=frames[-1].get('peak_Nm'),
                           terminal_status=frames[-1]['status'],
                           contiguous_pass_prefix_frames=next((r['step'] for r in frames
                                                                if r['status'] != 'force_pass'), len(frames)))
            products[topology][name] = summary
            save_csv(out, f'空间单足_{topology}_{name}_逐帧.csv', frames)
    return products


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--section', required=True, choices=['history','paths','spatial'])
    options = parser.parse_args()
    out = options.output.resolve()
    if out.exists():
        raise SystemExit('Use a new output directory for each replay.')
    out.mkdir(parents=True)
    inputs = [HISTORY_SOURCE, HISTORY_SCORE, C2_SOURCE, LEVEL_SOURCE, LEVEL_DENSE, WINDOW_SOURCE,
              ANCHORS, OLD / '最终数学回读汇总.json', E / 'E2_水平分支扩窗.json', E / 'E3_空间脚掌扩窗对照.json', LOCK]
    for name, mod in sorted(sys.modules.items()):
        src = getattr(mod, '__file__', None)
        if src and Path(src).parent == ROOT and Path(src).suffix=='.py':
            inputs.append(Path(src))
    inputs.append(Path(__file__))
    digest = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    save_json(out, '运行环境与输入指纹.json', dict(section=options.section, python=platform.python_version(),
              numpy=np.__version__, scipy=scipy.__version__, scipy_solver='HiGHS, no optimization starts',
              argv=sys.argv, source_sha256=digest))
    func = {'history':historical_pool,'paths':historical_and_planar,'spatial':spatial}[options.section]
    result = func(out)
    assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==v for p,v in digest.items())
    save_json(out, '复算汇总.json', result)
    print(json.dumps(result, ensure_ascii=False, default=value_json),flush=True)


if __name__ == '__main__':
    main()
