"""Pointwise caster travel and illustrative mass costs after fixed-path failure."""

import json
from dataclasses import replace

import numpy as np

import paraxis_contact_model as m
import paraxis_contact_paths as p


def main():
    study=json.loads((m.OUT/'第三轮_双腿路径与力平衡.json').read_text('utf-8'))
    output={}
    for name,d in p.read_designs().items():
        st=study[name]['snapshot']
        with np.load(m.OUT/f'{name}_best_trial.npz') as samples:
            n=len(samples['height'])
            h0=samples['height']
            dt=p.SECONDS/(n-1)
            results=[]
            for delta in (0.,.15,.3,.5):
                changed=replace(d,aux_added_mass=delta)
                losses=0; solves=0; maximum_force=0.; max_stroke=0.; first=None
                listed=study[name]['deployment']
                reached=[]
                for item in listed:
                    i=item['frame']
                    if not item['stroke_mm']:
                        losses+=1
                        continue
                    stroke=np.array(item['stroke_mm'])/1000
                    validate=m.contact_model(changed,samples['q'][i],*samples['posture'][i],
                                             15.,deploy=stroke)
                    if not validate['success'] or abs(validate['torque']).max()>m.LIMIT:
                        losses+=1
                        continue
                    solves+=1
                    normal=np.nan_to_num(validate['force'][:,2,2])
                    maximum_force=max(maximum_force,normal.max())
                    max_stroke=max(max_stroke,1000*max(stroke))
                    if first is None:
                        first=dict(t_s=i*dt,height_mm=h0[i]*1000,stroke_mm=1000*max(stroke))
                    reached.append([i*dt,h0[i]*1000,*list(1000*stroke),*normal])
                results.append(dict(extra_per_side_kg=delta,total_added_kg=2*delta,
                               mass_left_for_body_15kg=st['chassis_kg']-2*delta,
                               pointwise_recovered_frames=solves,remaining_failed_frames=losses,
                               first_recovered=first,max_required_stroke_mm=max_stroke,
                               max_one_caster_ground_load_N=maximum_force,
                               after_eight_seconds_max_stroke_mm=max((max(x[2:4]) for x in reached if x[0]>=8),default=0.)))
            output[name]=results
    (m.OUT/'第三轮_部署行程与质量代价.json').write_text(json.dumps(output,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
