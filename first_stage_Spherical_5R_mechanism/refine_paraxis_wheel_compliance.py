"""Audit the same suspension hardware on both handover paths, and smooth wheel loading."""

import csv
import json

import numpy as np

import paraxis_wheel_compliance as s


def main():
    name=s.OUT/'主轮柔顺筛选汇总.json'
    report=json.loads(name.read_text('utf-8'))
    design=s.foot.designs()['N0372']
    specs,springs=s.profiles()
    common=s.Spring(4.,20.,5.)
    comparison={}
    for h,spec in specs.items():
        for label,off,spring in (('F2',0.,None),('扭簧',0. if h==397 else -.06,springs[h])):
            case=report[str(h)][label]
            cfg=s.Spring(**case['published']['spring'])
            record=case['published']
            smooth=s.optimized_force_path(design,spec,cfg,off,spring,record)
            if smooth:
                s.m.r2.csv_rows(s.OUT/f'{h}mm_{label}_弹性轨迹.csv',list(s.data_rows(smooth)))
                record['smooth_load_checked']=True
                record['smooth_max_load_step_N']=float(np.max(np.abs(np.diff([f['force'][0,1,2] for f in smooth]))))
                record['smooth_peak_joint_Nm']=float(np.max([abs(f['motors']).max() for f in smooth]))
            if label=='扭簧':
                a=s.path_geometry(design,spec,81)
                opts=s.endpoint_options(design,spec)
                p=s.numerical_plan(design,spec,a,common,off,spring,opts)
                trajectory=s.optimized_force_path(design,spec,common,off,spring,p) if p['reached'] else None
                if trajectory:
                    s.m.r2.csv_rows(s.OUT/f'{h}mm_扭簧_同一柔顺件.csv',list(s.data_rows(trajectory)))
                    ending=trajectory[-1]['raw']
                    nominal=s.raw_pose(design,ending['q'],ending['pitch'],ending['body_height'])
                    p.update(smoothed_delta_N=float(np.max(abs(np.diff([row['force'][0,1,2] for row in trajectory])))),
                             min_mu_at_29N=s.min_mu(nominal,common,off,spring,(s.REACH,0.)),
                             all_max_joint_Nm=float(max(abs(x['motors']).max() for x in trajectory)))
                p['dense_smooth']=bool(trajectory)
                with (s.OUT/f'{h}mm_参数筛选.csv').open(encoding='utf-8-sig') as stream:
                    grid=list(csv.DictReader(stream))
                counts={}
                for e in s.EXTENSIONS:
                    for f in s.PRELOAD:
                        records=[x for x in grid if x['hypothesis']=='扭簧' and
                                 float(x['extension'])==e and float(x['preload'])==f]
                        counts[f'伸出{e:g}预紧{f:g}']=sum(x['reached']=='True' for x in records)
                comparison[h]=dict(common_profile=p,hardware=s.asdict(common),success_by_extension_preload=counts)
                print(h,p,flush=True)
    (s.OUT/'同一柔顺件与扭簧对照.json').write_text(json.dumps(comparison,ensure_ascii=False,indent=2),'utf-8')
    name.write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
