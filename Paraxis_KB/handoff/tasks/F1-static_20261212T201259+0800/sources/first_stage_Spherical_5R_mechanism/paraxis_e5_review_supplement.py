"""Build the E5 review handoff and prepare fixed-path mathematical readback."""

import csv
import json

import numpy as np
from scipy.optimize import linprog

import paraxis_stage_d_common as d
import paraxis_stage_e_level as level
from paraxis_stage_e_common import OUT, read_json, read_table, signature
from paraxis_stage_e_workspace import planar, rich_planar


TARGET = OUT / '第三轮实体研究_联合审核交接'
HORIZONTAL = OUT / 'E2_45_level_0_41_逐帧.csv'
SPATIAL = OUT / 'E3_嵌套角窗保持与接续.json'
POSES = OUT / 'E4_E5_关键姿态与扫掠索引_v1.json'


def csv_output(name, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with (TARGET / name).open('w', encoding='utf-8-sig', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def json_output(name, value):
    (TARGET / name).write_text(json.dumps(value, ensure_ascii=False, indent=2,
                                   allow_nan=False, default=lambda x: x.tolist()), encoding='utf-8')


def path_data():
    archived = read_json(OUT / 'E2_水平分支扩窗.json')
    base = level.prefix()
    _, old, _, _ = d.baseline()
    _, sole, cx = level.paths.config(450)
    T = old[-1]['config']['angle'][0]
    design = level.DESIGN
    landing = np.arcsin((.050 - design.radius) / ((1 - design.wheel_ratio) * design.lengths[2]))
    choices = []
    first = base[-1]
    for j, goal in enumerate(archived['full_replay'][0]['segments']):
        end = (goal['end_H_mm']/1000, np.deg2rad(goal['end_pitch_deg']), goal['right_E_x_mm']/1000)
        choices.append((first, j, end))
        first = level.branch(first, j, end, 41, T, landing, .039)[-1]
    return base, choices, sole, cx, T, landing, old[793]['law']


def solve(m, eq=None, b=None, u=None, bounds=None, c=None):
    return linprog(np.r_[np.zeros(len(m['bounds'])-1), 1.] if c is None else c,
                   A_eq=m['eq'] if eq is None else eq, b_eq=m['b'] if b is None else b,
                   A_ub=m['ub'], b_ub=m['u'] if u is None else u,
                   bounds=m['bounds'] if bounds is None else bounds, method='highs')


def c2_diagnose(frames, trace, sole, cx, laws):
    rows = []
    for i in range(213, len(frames)):
        rec, src = frames[i], trace[i]
        m = level.matrix(rec, sole, cx, laws, mu=.50, edge=.003)
        row = dict(step=i, stage=rec['tag'], left_mode=rec['mode'][0], right_mode=rec['mode'][1],
                   required_clearance_mm=1000*rec['z'], geometry_admissible=m is not None)
        if m is None:
            rows.append(row)
            continue
        v = solve(m)
        row['baseline_feasible'] = bool(v.success)
        planted = [j for j in range(2) if 'E' in rec['mode'][j]]
        row['reference_motor_peak_Nm'] = max(abs(m['reference_motor']))
        row['stow_motor_peak_Nm'] = max(abs(m['stop_motor']))
        for j, leg in enumerate('LR'):
            row[f'{leg}_clearance_mm'] = 1000*m['foot_gap'][j]
            row[f'{leg}_pitch_deg'] = np.rad2deg(m['angles'][j])
            row[f'{leg}_stop_reaction_Nm'] = m['stop_foot'][j]
        if v.success:
            rows.append(row)
            continue
        take = np.ones(len(m['b']), dtype=bool)
        take[6:6+len(planted)] = False
        # The individual projections can overlap both requested moments even when the joint pair is infeasible.
        n = len(m['bounds'])
        cost = np.r_[np.zeros(n), 1.]
        press = m['eq'][~take]
        keep = np.pad(m['eq'][take],((0,0),(0,1)))
        slack = linprog(cost,A_eq=keep,b_eq=m['b'][take],
                        A_ub=np.vstack((np.pad(m['ub'],((0,0),(0,1))),
                                         np.column_stack((press,-np.ones(len(press)))),
                                         np.column_stack((-press,-np.ones(len(press)))))),
                        b_ub=np.r_[m['u'],m['b'][~take],-m['b'][~take]],
                        bounds=m['bounds']+[(0.,None)],method='highs')
        if slack.success:
            row['joint_minimum_pitch_residual_inf_norm_Nm'] = slack.fun
        for k, j in enumerate(planted, 6):
            leg = 'LR'[j]
            row[f'{leg}_required_ground_pitch_Nm'] = m['b'][k]
            c = m['eq'][k]
            lo, hi = [solve(m, eq=m['eq'][take], b=m['b'][take], c=c * direction) for direction in (1., -1.)]
            if lo.success and hi.success:
                row[f'{leg}_admissible_pitch_min_Nm'] = lo.fun
                row[f'{leg}_admissible_pitch_max_Nm'] = -hi.fun
                row[f'{leg}_minimum_pitch_gap_Nm'] = max(lo.fun-m['b'][k], m['b'][k]+hi.fun, 0.)
        row['feasible_if_support_pitch_relaxed'] = bool(solve(m, eq=m['eq'][take], b=m['b'][take]).success)
        row['feasible_without_motor_cap'] = bool(solve(m, bounds=m['bounds'][:-1]+[(0., None)]).success)
        for name, key in [('without_reference_reaction', 'reference_motor'), ('without_stow_reaction', 'stop_motor')]:
            altered = m['u'].copy()
            delta = m[key]
            altered[-16:] += np.r_[-delta, delta]
            row[f'feasible_{name}'] = bool(solve(m, u=altered).success)
        row['ideal_right_normal_N'] = src['RE_Fz_N']
        rows.append(row)
    csv_output('C2水平复放_约束逐帧诊断.csv', rows)
    return rows


def main():
    TARGET.mkdir(exist_ok=True)
    original = read_table(HORIZONTAL)
    poses = planar(HORIZONTAL, 'E2_horizontal', 'ideal_sole_forward_quasistatic')
    key = [100, 212, 213, 214, 232, 233, 235, 244, 250, 253, 254, 255, 263, 264, 265, 295, 336, 337, 377, 393]
    for field, val in [('R_ODP_deg', 34.1550491258), ('R_OCP_deg', 47.7460833125)]:
        assert min(range(len(original)), key=lambda i: float(original[i][field])) == 264
        assert abs(float(original[264][field])-val)<1e-9
    dense = read_table(OUT / 'E2_加密复核_81_mu0.50_CoP3mm.csv')
    minima = {}
    for field in ('R_ODP_deg', 'R_OCP_deg'):
        r = min(dense, key=lambda x: float(x[field]))
        minima[field] = dict(step=int(r['step']), value_deg=float(r[field]))
    packet = []
    for i in key:
        r = rich_planar(poses[i])
        src = original[i]
        r.update(body_x_mm=float(src['world_body_x_mm']),
                 CDPEWA_global_xyz_mm=[[ [float(src[f'{leg}_{p}_{a}_mm']) for a in 'xyz'] for p in 'CDPEWA'] for leg in 'LR'],
                 sole_holding_moments_E_Nm=[[float(src[f'{s}_sole_{a}_hold_Nm']) for a in ('roll','pitch','yaw')] for s in 'LR'],
                 caster_gaps_mm=[float(src[f'{s}_aux_gap_mm']) for s in 'LR'])
        packet.append(r)
    s = read_json(SPATIAL)
    existing = read_json(POSES)
    ends = {}
    for topology,value in [('common_free_C2', 19.29862423899447), ('ideal', 18.86433437966245)]:
        x = next(r for r in s if (r['topology'], r['window'], r['theta_half'])==(topology,50,10))
        end = x['best_endpoint']
        assert abs(end['endpoint']['metrics']['peak_joint_with_reference_Nm']-value)<1.e-9
        ends[topology] = dict(candidate=end, poses=[r for r in existing['representative_poses'] if r['path']==end['selection_id']])
    json_output('实体优先姿态_v1.json', dict(schema='paraxis.e5.supplement/1', static_only=True, index='zero_based',
                source_hashes={p.name:signature(p) for p in (HORIZONTAL,SPATIAL,POSES)},
                horizontal_394_samples=packet, horizontal_554_dense_fold_minima=minima,
                spatial_comparisons=ends, hardware_limits=dict(hard=None,controller=None,encoder_zero=None)))
    base, choice, sole, cx, T, landing, laws = path_data()
    tests=[]
    seq=None
    for n in (41,81):
        result, trace, current = level.replay_full(base,choice,sole,cx,T,landing,n,.039,45,mu=.45,edge=.005)
        assert result['status']=='complete_sampled' and result['split_tread_continuous_math']
        prefix='split_'
        forces=np.array([[v[f'{prefix}{j}{c}_F{a}_N'] for j in 'LR' for c in 'EWA' for a in 'xyz'] for v in trace]).reshape(len(trace),6,3)
        result['split_max_adjacent_group_component_change_N']=float(abs(np.diff(forces,axis=0)).max())
        result['split_force_balance_max_N']=float(abs(forces.sum(1)-[0,0,147.15]).max())
        assert result['split_max_adjacent_group_component_change_N']<2.5000001
        assert result['split_force_balance_max_N']<1e-7
        result['split_peak_friction_utilization']=max(v['split_max_friction_use'] for v in trace)
        name=f'严格接触_分带辅轮_{len(trace)}样点.csv'
        csv_output(name,trace)
        tests.append(dict(result,source=name,mu=.45,cop_min_distance_to_edge_mm=5.,stage_samples=n))
        if n==41:
            seq=current
    failed = [r for r in c2_diagnose(seq, original, sole, cx, laws) if not r.get('baseline_feasible')]
    comparison = read_table(OUT/'E2_C2脚掌固定路径逐帧对照.csv')
    assert [r['step'] for r in failed]==[int(r['step']) for r in comparison if r['status']!='point_pass']
    json_output('数学回读准备_结果.json', dict(strict_split=tests, original_c2_failure_frames=[r['step'] for r in failed],
                maximum_joint_pitch_residual_Nm=max(r['joint_minimum_pitch_residual_inf_norm_Nm'] for r in failed),
                release_with_support_pitch_constraint_removed=[r['step'] for r in failed if r.get('feasible_if_support_pitch_relaxed')],
                release_without_torque_cap=[r['step'] for r in failed if r.get('feasible_without_motor_cap')],
                release_without_reference_moment=[r['step'] for r in failed if r.get('feasible_without_reference_reaction')],
                release_without_stow_moment=[r['step'] for r in failed if r.get('feasible_without_stow_reaction')],
                diagnostic_scope='one-at-a-time fixed-geometry LP constraint removal, never a pass for passive mechanics'))


if __name__=='__main__':
    main()
