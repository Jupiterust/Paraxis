"""Compare ankle laws on the stored poses, including free potential equilibrium."""

from dataclasses import asdict, replace
import json

import numpy as np

import paraxis_round4_joint as j
import paraxis_staged_foot as s


def installed_pair(pair, width, stiffness=1., rest=0., travel=1.):
    # Same cam shape and spring, separate installation phases.
    l, r = pair
    common_width = width * max(l.schedule_width, r.schedule_width)
    return tuple(replace(l, schedule_start=a.schedule_start+a.schedule_width-common_width,
                         schedule_width=common_width, stiffness=l.stiffness*stiffness,
                         rest=l.rest+rest, schedule_gain=l.schedule_gain*travel)
                 for a in pair)


def law_for_row(case, row, pair):
    base = row['law']
    if case == 'original':
        return base
    if case == 'CE':
        return s.Elastic(4.02, -5.65/4.02, 1., 0.)
    if case == 'body':
        return s.Elastic(1., 0., 0., 0., body=1.)
    if isinstance(base, tuple):
        return pair
    if base.stow_gain:
        return pair[0]
    if not base.schedule_gain:
        return base
    return replace(pair[0], stow_gain=0.)


def evaluate(rows, sole, cx, label, pair):
    frames = []
    for i, row in enumerate(rows):
        st = row['config']
        law = law_for_row(label, row, pair)
        refs, jac = s.reference(st, law)
        laws = law if isinstance(law, tuple) else (law, law)
        for leg in range(2):
            if 'E' in row['mode'][leg]:
                continue
            e = laws[leg]
            free, derivative = s.free_angle(refs[leg], e, cx)
            hz = st['xyz'][leg, 3, 2]+row['h']
            gap = s.sole_gap(hz, free, sole)
            spring = -e.stiffness*(free-refs[leg]-e.rest)
            spans = s.angle_cap(hz, sole, row['z'])
            stop = None
            if spans is not None:
                at = float(np.clip(free, spans[0], spans[1]))
                stop = e.stiffness*(at-refs[leg]-e.rest)+s.FOOT_MASS*s.m.G*s.foot_coords(at, cx)[0]
            frames.append(dict(law=label, step=i, stage=row['tag'], leg='LR'[leg], free_angle_deg=np.rad2deg(free),
                               free_gap_mm=1000*gap, requested_gap_mm=1000*row['z'],
                               equilibrium_slope_Nm_per_rad=derivative, free_spring_Nm=spring,
                               necessary_stop_Nm=stop, ref_q_norm=np.linalg.norm(jac[leg])))
    terminal = [a for a in frames if a['step'] == len(rows)-1]
    worst = min(frames, key=lambda a: a['free_gap_mm']-a['requested_gap_mm'])
    return dict(free_terminal_mm=[a['free_gap_mm'] for a in terminal],
                natural20_over_wheel_segment=all(a['free_gap_mm'] >= 20.-.001 for a in frames
                                               if a['stage'] in ('right_aux_zero','right_aux_ramp')),
                natural39_at_terminal=all(a['free_gap_mm'] >= 39.-.001 for a in terminal),
                worst_step=worst['step'], worst_leg=worst['leg'],
                worst_scheduled_deficit_mm=worst['requested_gap_mm']-worst['free_gap_mm'],
                stable_min_Nm_per_rad=min(a['equilibrium_slope_Nm_per_rad'] for a in frames),
                largest_holding_moment_Nm=max(abs(a['necessary_stop_Nm']) for a in frames
                                              if a['necessary_stop_Nm'] is not None)), frames


def main():
    rows, sole, cx = j.records()
    base = rows[-1]['law']
    designs = [
        ('original', base), ('CE', base), ('body', base),
        ('mirror', installed_pair(base, 1.)),
        ('mirror_wide', installed_pair(base, 1.25)),
        ('mirror_wide_low_k', installed_pair(base, 1.25, .85)),
        ('mirror_wide_less_gain', installed_pair(base, 1.25, .90, np.deg2rad(2.), .90)),
    ]
    result, series = {}, []
    for label, pair in designs:
        d, frames = evaluate(rows, sole, cx, label, pair)
        series.extend(frames)
        d['laws'] = [asdict(a) for a in pair] if label not in ('CE','body') else [asdict(law_for_row(label, rows[-1], pair))]
        d['peak_OC_reference_slope'] = [1.5*abs(a.schedule_gain)/a.schedule_width for a in pair] if label not in ('CE','body') else [0.]
        if label not in ('original','body'):
            use = [dict(row, law=law_for_row(label,row,pair)) for row in rows]
            d['fixed_path_contact'], _ = j.solve(use,sole,cx)
            if label=='mirror':
                dense = j.make_dense(rows)
                dense = [dict(row, law=law_for_row(label,row,pair)) for row in dense]
                for mu in (.50,.40):
                    metric, sol = j.solve(dense,sole,cx,mu=mu)
                    d[f'dense_mu{int(mu*100)}']=metric
                    if sol is not None:
                        s.m.r2.csv_rows(j.OUT/f'397mm_同参考异相安装_mu{int(mu*100)}.csv',sol)
        result[label] = d
        print(label, d['free_terminal_mm'], d['worst_scheduled_deficit_mm'], d.get('fixed_path_contact'), flush=True)
    s.m.r2.csv_rows(j.OUT/'P1_脚掌自由回位与收纳需求.csv',series)
    (j.OUT/'P1_弹性参考对照.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')


if __name__ == '__main__':
    main()
