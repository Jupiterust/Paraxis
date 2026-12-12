"""Read Phase C evidence and replay selected frames with split caster treads."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation

import paraxis_round4_joint as joint
import paraxis_round5_loads as old
import paraxis_stage_b_regression as regression
from paraxis_stage_b_interface import OUT as STAGE_B


STAGE_C = STAGE_B.parent / '第五轮_阶段C实体迭代'
CAD = STAGE_C / 'SolidWorks_实体复核'
OUT = STAGE_C / '数学与实体联合复核'
STEPS = (158, 159, 160, 793, 794, 795, 1089)
BANDS_MM = ((-20., -12.), (12., 20.))
CAP = 11.16


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def read_table(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as src:
        return list(csv.DictReader(src, delimiter=delimiter))


def write_table(name, rows):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as dst:
        writer = csv.DictWriter(dst, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def signature(path):
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.is_file() else None


def audit_native(cad):
    manifest = read_json(CAD / '阶段C_原生文件清单.json')
    baseline = STAGE_B.parent
    prior = read_table(baseline / '第五轮_阶段A数学复审' / '本阶段只读源文件指纹.csv')
    groups = {'original_skeleton': cad['source_SHA256'],
              'original_ankle': cad['past_ankle_part_SHA256'],
              'phase_b_handoff': {v['path']: v['sha256'] for v in cad['inputs_SHA256'].values()},
              'historical_stage_a_manifest': {str(baseline / r['file']): r['sha256'] for r in prior},
              'phase_c_isolated_part': manifest['isolated_part_SHA256'],
              'phase_c_assembly': {v['assembly']: v['SHA256'] for v in manifest['studies']}}
    checks = []
    for group, files in groups.items():
        for source, expected in files.items():
            path = Path(source)
            actual = signature(path)
            checks.append(dict(group=group, source=source, expected_sha256=expected,
                               actual_sha256=actual, matches=expected == actual))
    write_table('文件指纹复核.csv', checks)
    isolated = (CAD / 'Parts').resolve()
    dependencies = {str(Path(p).resolve()) for study in manifest['studies'] for p in study['part_dependencies']}
    external = sorted(p for p in dependencies if Path(p).parent != isolated or not Path(p).is_file())
    counts = {group: dict(total=len(files), matched=sum(r['matches'] for r in checks if r['group'] == group))
              for group, files in groups.items()}
    tables = {p.name: len(read_table(p)) for p in sorted(CAD.glob('*.csv'))}
    shape_input = (CAD / cad['shape_input']).read_text(encoding='utf-8-sig').splitlines()
    shape_operations = Counter(line.split('\t')[0] for line in shape_input if line)
    axes = read_json(CAD / '阶段C_脚掌轴读回.json')
    duplicates = [p for p in (CAD / 'temp').iterdir() if p.suffix.lower() in ('.csv', '.tsv', '.json', '.md')]
    return dict(hashes=counts, declared_unique_dependencies=len(dependencies), external_or_missing=external,
                cad_table_rows=tables, shape_operations=dict(shape_operations),
                foot_axes=len(axes), listed_studies=len(manifest['studies']),
                packaged_metadata_comparison={p.name: signature(p) == signature(CAD / p.name) for p in duplicates})


def check_native_frames(cad, trace):
    rows = []
    lengths = cad['kinematics_edits']['all_original_lengths_mm']
    actuator_columns = {f'{leg}.G2.J{axis}': f'M{3+4*i+j}_angle_rel_deg'
                        for i, leg in enumerate('LR') for j, axis in enumerate((1, 5))}
    for f in cad['native_frames']:
        step = f['step']
        source = trace[step]
        gaps = {}
        checks = {}
        for leg in 'LR':
            for sub, column in [('main_wheel', 'wheel_gap_mm'), ('aux', 'aux_gap_mm'), ('sole', 'clearance_mm')]:
                names = ('aux_tire', 'aux_wheel') if sub == 'aux' else (sub,)
                value = next(f['ground_mm'][f'{leg}.{name}'] for name in names if f'{leg}.{name}' in f['ground_mm'])
                gaps[f'{leg}_{sub}_delta_mm'] = value - float(source[f'{leg}_{column}'])
            names = {'C': 'C_envelope', 'D': 'D_envelope', 'P': 'P_envelope', 'E': 'E_envelope'}
            centres = {k: np.asarray(f['center_and_axes'][f'{leg}.{name}']['center_mm']) for k, name in names.items()}
            centres['O'] = np.array(f['pose_mathematics']['legs']['LR'.index(leg)]['O_world_mm'])
            checks.update({f'{leg}_{AB}_length_residual_mm': np.linalg.norm(centres[AB[0]] - centres[AB[1]]) - value
                           for AB, value in lengths.items()})
        residual = max(abs(a['relative_angle_native_deg'] - float(source[actuator_columns[a['id']]]))
                       for a in f['active_readback_G2'])
        rows.append(dict(step=step, variant=f['variant'], forbidden_pairs=f['unacceptable_pair_count'],
                         center_error_mm=f['max_center_error_mm'], axis_error_deg=f['max_axis_error_deg'],
                         active_angle_error_deg=residual, **gaps, **checks))
    write_table('原生与数学逐姿态差.csv', rows)
    return dict(samples=sorted({f['step'] for f in rows}), variants=dict(Counter(f['variant'] for f in rows)),
                center_max_mm=max(f['center_error_mm'] for f in rows), axis_max_deg=max(f['axis_error_deg'] for f in rows),
                length_reference_max_difference_mm=max(abs(f[k]) for f in rows for k in f if k.endswith('_length_residual_mm')),
                corrected_ground_max_difference_mm=max(abs(f[k]) for f in rows for k in f if k.endswith('_delta_mm')),
                G2_active_max_difference_deg=max(f['active_angle_error_deg'] for f in rows))


def angles(label, trace):
    rows = []
    for i, r in enumerate(trace):
        assert int(r['step']) == i
        q = np.array([float(r[f'M{j}_angle_rel_deg']) for j in range(1, 9)])
        m = np.max(abs(q))
        rows.append(dict(path=label, step=i, stage=r['stage'], height_mm=float(r['height_mm']),
                         maximum_deg=m, limiting_motor='/'.join(f'M{j+1}' for j in np.flatnonzero(np.isclose(abs(q), m, atol=1e-8, rtol=0))),
                         **{f'margin_{w}_deg': w-m for w in (35, 38, 40)}))
    limits = {}
    for window in (35, 38, 40):
        fail = [r['step'] for r in rows if r['maximum_deg'] > window+1e-8]
        spans = []
        for step in fail:
            if not spans or step > spans[-1][-1]+1:
                spans.append([step, step])
            else:
                spans[-1][-1] = step
        limits[window] = dict(failing=len(fail), feasible=len(trace)-len(fail), zero_based_inclusive=spans)
    maximum = max(r['maximum_deg'] for r in rows)
    return rows, dict(peak_deg=maximum, peak_frames=[r['step'] for r in rows if abs(r['maximum_deg']-maximum)<1e-8], windows=limits)


def folding_angles(cad):
    rows = []
    for f in cad['native_frames']:
        if f['variant'] != 'base':
            continue
        for g in f['pose_mathematics']['legs']:
            points = dict(zip('CDPEWA', np.asarray(g['C_D_P_E_W_A_world_mm'])))
            points['O'] = np.asarray(g['O_world_mm'])
            row = dict(step=f['step'], leg=g['leg'])
            for name in ('ODP', 'OCP', 'CPD', 'EPD'):
                a, b, c = (points[k] for k in name)
                u, v = a-b, c-b
                row[f'{name}_deg'] = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(u, v)), u@v))
            rows.append(row)
    write_table('折叠铰位几何夹角.csv', rows)


def split_matrix(data, st, offsets_mm, archived):
    """Extend the legacy force system with independent normal loads at caster edges."""
    centers = [(i, leg) for i, (leg, typ, _) in enumerate(data['contact_blocks']) if typ == 2]
    size = len(data['bounds']) + len(centers)*len(offsets_mm)
    matr = {k: np.pad(data[k], ((0, 0), (0, size-data['eq'].shape[1])))
            for k in ('eq', 'ub', 'm_motor')}
    bounds = list(data['bounds'])
    group = {key: [] for _, key in centers}
    for block, leg in centers:
        src = 3*block+2
        bounds[src] = (0., 0.)
        for mm in offsets_mm:
            idx = len(bounds)
            bounds.append((0., None))
            group[leg].append((mm, idx))
            for k, v in matr.items():
                v[:, idx] = v[:, src]
            # Offset location p+t*n: Dp + omega cross (t*n) via virtual work.
            r = mm/1000 * st['n'][leg]
            delta = st['decode'][leg] @ np.cross(st['angular'][leg].T, r)[:, 2]
            matr['eq'][3:6, idx] += np.cross(r, [0., 0., 1.])
            matr['m_motor'][4*leg:4*leg+4, idx] += delta
            delta8 = np.zeros(8)
            delta8[4*leg:4*leg+4] = delta
            matr['ub'][-16:, idx] += np.r_[-delta8, delta8]
    original_force = data['force'].reshape(18, -1).copy()
    force = np.pad(original_force, ((0, 0), (0, size-original_force.shape[1])))
    for leg, pairs in group.items():
        force[9*leg+8, [idx for _, idx in pairs]] = 1.
    # Hold historical group totals so split-induced changes can be attributed to contact line alone.
    totals = [float(archived[f'{leg}{part}_F{axis}_N']) for leg in 'LR' for part in 'EWA' for axis in 'xyz']
    matr['eq'] = np.vstack((matr['eq'], force))
    b = np.r_[data['b'], totals]
    obj = np.zeros(size)
    obj[len(data['bounds'])-1] = 1.
    return matr, b, bounds, group, obj


def contact_replay(trace):
    known, sole, cx = joint.records()
    archived = regression.line_394(known, sole, cx, 'C2_quintic_width_1.25')
    assert len(archived) == len(trace)
    extra = {next(i for i, r in enumerate(trace) if r['stage'] == s) for s in ('right_aux_zero', 'right_aux_ramp')}
    extra |= {next(i for i, r in enumerate(trace) if 'A' in r['L_mode']),
              next(i for i, r in enumerate(trace) if float(r['LA_Fz_N']) > 1e-7)}
    steps = sorted(set(STEPS) | extra)
    sample = [dict(archived[i], config=regression.wheel_replace(archived[i]['config'])) for i in steps]
    matrices, failed = joint.assemble(sample, sole, cx, .45, .005, CAP, 15., {}, .10)
    assert failed is None
    results, band_results, one_band = [], [], []
    for step, rec, data in zip(steps, sample, matrices):
        assert max(abs(rec['config']['n'][:, 2])) < 1e-10
        assert abs(rec['h']*1000 - float(trace[step]['height_mm'])) < 1e-8
        for label, offsets in [('center', (0.,)), ('split_four_edges', (-20., -12., 12., 20.))]:
            mat, b, bounds, group, obj = split_matrix(data, rec['config'], offsets, trace[step])
            def solve(objective):
                return linprog(objective, A_eq=mat['eq'], b_eq=b, A_ub=mat['ub'], b_ub=data['u'],
                               bounds=bounds, method='highs')

            result = solve(obj)
            if not result.success:
                raise RuntimeError(f'Contact replay failed at {step} / {label}: {result.message}')
            torques = -(mat['m_motor']@result.x + data['g_motor'])
            if label == 'center':
                historical = [float(trace[step][f'M{j+1}_Nm']) for j in range(8)]
                np.testing.assert_allclose(torques, historical, atol=1e-7, rtol=0.)
            # The terminal sample occupies the last row of assemble(), which retains both 10 N floors.
            in_use = [(leg, typ, xy) for leg, typ, xy in data['contact_blocks']
                      if float(trace[step][f'{"LR"[leg]}{"EWA"[typ]}_Fz_N']) > 1e-7]
            hull_points = [xy+rec['config']['n'][leg, :2]*t/1000
                           for leg, typ, xy in in_use for t in (offsets if typ == 2 else (0.,))]
            hull = ConvexHull(np.unique(np.asarray(hull_points), axis=0))
            support = min(-(hull.equations[:, :2] @ data['com'][:2]+hull.equations[:, 2]))
            results.append(dict(step=step, mode=label, stage=trace[step]['stage'],
                                peak_torque_Nm=max(abs(torques)), residual_eq=max(abs(mat['eq']@result.x-b)),
                                support_margin_mm=1000*support, support_area_mm2=1e6*hull.volume,
                                **{f'M{j+1}_Nm': v for j, v in enumerate(torques)}))
            if label != 'split_four_edges':
                continue
            for leg, pairs in group.items():
                t = np.zeros(len(bounds))
                t[[idx for mm, idx in pairs if mm > 0.]] = 1.
                roll = np.zeros(len(bounds))
                for mm, j in pairs:
                    roll[j] = mm/1000*rec['config']['n'][leg, 1]
                bounds_for = [solve(s*v) for v in (t, roll) for s in (1., -1.)]
                assert all(x.success for x in bounds_for)
                band_results.append(dict(step=step, leg='LR'[leg],
                                         total_normal_N=float(trace[step][f'{"LR"[leg]}A_Fz_N']),
                                         sample_plus_N=t@result.x, min_plus_N=t@bounds_for[0].x, max_plus_N=t@bounds_for[1].x,
                                         sample_roll_about_thin_Nm=roll@result.x,
                                         min_roll_about_thin_Nm=roll@bounds_for[2].x,
                                         max_roll_about_thin_Nm=roll@bounds_for[3].x))
            if step == 1089:
                for leg, pairs in group.items():
                    for sign in (-1, 1):
                        restricted = list(bounds)
                        for mm, j in pairs:
                            if sign*mm < 0:
                                restricted[j] = (0., 0.)
                        outcome = linprog(obj, A_eq=mat['eq'], b_eq=b, A_ub=mat['ub'], b_ub=data['u'],
                                          bounds=restricted, method='highs')
                        one_band.append(dict(leg='LR'[leg], allowed_band='+' if sign > 0 else '-',
                                             fixed_resultants_feasible=outcome.success, solver_status=outcome.status))
    write_table('分带辅轮关键帧接触复算.csv', results)
    write_table('分带辅轮载荷与横滚范围.csv', band_results)
    return results, band_results, one_band


def tilt_check(radius, archived_terminal, native):
    # Sweep axle camber while keeping each caster centre fixed at its level-ground altitude.
    frame = next(a for a in native['native_frames'] if a['step'] == 1089 and a['variant'] == 'base')
    fz = float(archived_terminal['LA_Fz_N'])
    rows = []
    for deg in (-20., -10., -5., -1., 0., 1., 5., 10., 20.):
        angles = np.deg2rad(deg)
        n = np.array([0., np.cos(angles), np.sin(angles)])
        z = np.array([0., 0., 1.])
        down = z-n[2]*n
        central = -radius*down/np.linalg.norm(down)
        # Independently enumerate the cylinder perimeter to check the support function.
        rot = Rotation.from_rotvec(np.linspace(0., 2*np.pi, 721)[:, None]*n[None, :])
        segments = np.array([central + t*n for interval in BANDS_MM for t in interval])
        min_band_z = np.min(segments[:, 2].reshape(2, 2), axis=1)
        sampled = min(np.min((rot.apply(central)+t*n)[:, 2]) for interval in BANDS_MM for t in interval)
        assert abs(sampled-min(min_band_z)) < 1e-10
        i = int(np.argmin(segments[:, 2]))
        rows.append(dict(camber_deg=deg, centre_z_mm=radius, thin_low_z_mm=radius+central[2],
                         original_22mm_low_z_mm=radius+central[2]-11*abs(n[2]),
                         split_low_z_mm=radius+min(min_band_z), band_gap_mm=abs(np.diff(min_band_z)[0]),
                         active_band=('both possible' if deg == 0. else ('minus' if i < 2 else 'plus')),
                         split_relative_thin_roll_for_LA_Nm='' if deg == 0. else (segments[i, 1]-central[1])*fz/1000,
                         L_aux_base_ground_mm=frame['ground_mm']['L.aux_wheel']))
    write_table('辅轮倾转接地灵敏度.csv', rows)
    return rows


def endpoint_versions():
    source = read_json(old.OUT / '统一载荷_五杆与球面雅可比.json')
    cases = []
    for key in ('pose_A', 'pose_B'):
        h = next(c for c in source[key]['cases'] if c['case'] == 'balanced_Fz_through_system_COM')
        f = np.array(h['external_wrench_at_E'])
        cop = [-1000*f[4]/f[2], 1000*f[3]/f[2]]
        cases.append(dict(version=source[key]['label'], peak_Nm=h['peak_Nm'], cop_rel_E_mm=cop,
                          wrench_about_E=f, edge_mm=min(90-abs(cop[0]), 50-abs(cop[1]))))
    for r in read_json(STAGE_B / 'B2_约束消融与候选评估.json')['compared']:
        if r['id'] in ('N0372', 'H4008'):
            h = r['results_3D']['15kg']
            cases.append(dict(version=f"stageB_{r['id']}_5mm", peak_Nm=h['peak_Nm'], cop_rel_E_mm=h['CoP_rel_mm'],
                              moments_about_E_Nm=h['external_M_E_Nm'],
                              edge_mm=min(90-abs(h['CoP_rel_mm'][0]), 50-abs(h['CoP_rel_mm'][1])),
                              max_abs_motor_angle_deg=max(abs(np.asarray(h['actuator_relative_deg']).ravel()))))
    return cases


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cad = read_json(CAD / '阶段C_实体复核_v1.json')
    c1 = read_table(STAGE_B / 'B4_394_C1_cubic_有限宽平面逐帧.csv')
    c2 = read_table(STAGE_B / 'B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv')
    audit = audit_native(cad)
    frame_audit = check_native_frames(cad, c2)
    folding_angles(cad)
    a1, s1 = angles('C1', c1)
    a2, s2 = angles('C2', c2)
    write_table('主动角窗逐帧敏感性.csv', a1+a2)
    forces, bands, one_band = contact_replay(c2)
    tilt = tilt_check(cad['kinematics_edits']['wheel_radii_mm']['A'], c2[-1], cad)
    events = {i: {k: c2[i][k] for k in ('height_mm', 'stage', 'L_mode', 'R_mode', 'L_clearance_mm',
               'R_clearance_mm', 'LW_Fz_N', 'LA_Fz_N', 'RW_Fz_N', 'RA_Fz_N', 'loaded_sole_min_CoP_mm')}
              for i in STEPS}
    result = dict(native_audit=audit, frames=frame_audit, kinematics=cad['kinematics_edits'],
                  hardware=cad['hardware'], window_sensitivity=dict(C1=s1, C2=s2), events=events,
                  endpoints=endpoint_versions(), selected_contact_frames=sorted({r['step'] for r in forces}),
                  maximum_replay_residual=max(r['residual_eq'] for r in forces),
                  terminal_replay=[r for r in forces if r['step'] == 1089],
                  terminal_band_loads=[r for r in bands if r['step'] == 1089], terminal_one_band=one_band, tilt=tilt,
                  scope='fixed selected C2 frames only, unchanged contact group resultants, rigid caster normals; no new full-path certification')
    (OUT / '阶段C_联合复算汇总.json').write_text(json.dumps(result, indent=2, ensure_ascii=False,
                     allow_nan=False, default=lambda x: x.tolist()), encoding='utf-8')
    print('Studies:', audit['listed_studies'], 'samples:', frame_audit['samples'], 'replayed:', result['selected_contact_frames'])


if __name__ == '__main__':
    main()
