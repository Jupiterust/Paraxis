"""Reshape the first-wheel approach while anchoring both original foot locations."""

from itertools import product
import json

import numpy as np
from scipy.optimize import linprog

import paraxis_round4_joint as j
import paraxis_round4_reference as ref
import paraxis_staged_foot as s
import paraxis_staged_paths as p


def local_model(row, st, h, sole, cx, mu=.5, edge=.005, motor=11.16):
    return s.statics(st,h,row['law'],sole,cx,row['mode'],normal=row['normal'],
                     mu=mu,edge=edge,motor_limit=motor,air_model=row['air'],matrix=True)


def fit(row, st, h, sole, cx):
    x = local_model(row,st,h,sole,cx)
    if x is None:
        return None
    cost = np.zeros(len(x['bounds']))
    cost[-1] = 1.
    opt = linprog(cost,A_eq=x['eq'],b_eq=x['b'],A_ub=x['ub'],b_ub=x['u'],bounds=x['bounds'],method='highs')
    return opt.fun if opt.success else None


def main():
    rows,sole,cx=j.records()
    gate=80
    before=65
    after=90
    original=rows[gate]
    h0=original['h']
    old=original['config']
    left_angle=old['angle'][0]
    rx0=old['xyz'][1,3,0]
    spread=old['xyz'][0,3,0]-rx0
    oc=p.d.lengths[0]
    lever=p.d.radius-p.d.wheel_ratio*p.d.lengths[2]*np.sin(left_angle)
    def aligned_x(h):
        return rx0+np.sqrt(oc**2-(lever-h0)**2)-np.sqrt(oc**2-(lever-h)**2)
    def candidate(h,pitch):
        q=p.wheel_at(0,h,pitch,left_angle,aligned_x(h))
        return s.prepare(p.d,q,pitch) if p.valid(q,pitch) else None
    found=[]
    for dh,degree in product(np.arange(-.015,.0151,.0015),np.arange(-5.,5.01,.25)):
        new=candidate(h0+dh,np.deg2rad(degree))
        if new is None:
            continue
        nm=fit(original,new,h0+dh,sole,cx)
        if nm is not None:
            found.append((abs(dh)+.001*abs(degree),dh,degree,nm))
    result=dict(grid=21*41,pointwise_landing_candidates=len(found),connected=False)
    if found:
        result['best_endpoints']=[dict(height_mm=1000*(h0+z[1]),pitch_deg=z[2],torque_Nm=z[3])
                                  for z in sorted(found)[:8]]
    for _,dh,degree,_ in sorted(found)[:28]:
        shift_x=aligned_x(h0+dh)-rx0
        derived=rows.copy()
        for i in range(before,after):
            r=rows[i]
            t=(i-before)/(gate-before) if i<gate else (after-i)/(after-gate)
            blend=t*t*(3-2*t)
            h=r['h']+dh*blend
            angle=r['config']['pitch']+np.deg2rad(degree)*blend
            if i<gate:
                x=r['config']['xyz'][1,3,0]+shift_x*blend
                q=p.at_feet(h,x+spread/2,angle,spread)
                st=s.prepare(p.d,q,angle) if p.valid(q,angle) else None
            else:
                st=candidate(h,angle)
            if st is None or fit(r,st,h,sole,cx) is None:
                break
            derived[i]=dict(r,h=h,config=st)
        else:
            metric,v=j.solve(derived,sole,cx,edge=.005)
            if v is not None:
                result.update(connected=True,landing_shift_mm=1000*dh,landing_pitch_deg=degree,frames=metric)
                s.m.r2.csv_rows(j.OUT/'397mm_首触重优化_CoP5.csv',v)
                dense=j.make_dense(derived)
                if dense is not None:
                    metric,v=j.solve(dense,sole,cx,edge=.005)
                    result['dense']=metric
                    if v is not None:
                        s.m.r2.csv_rows(j.OUT/'397mm_首触重优化_CoP5_加密.csv',v)
                    pair=ref.installed_pair(dense[-1]['law'],1.)
                    mirror=[dict(r,law=ref.law_for_row('mirror',r,pair)) for r in dense]
                    result['joint_reference_and_landing']={}
                    for mu in (.50,.45,.40):
                        info, trace=j.solve(mirror,sole,cx,edge=.005,mu=mu)
                        result['joint_reference_and_landing'][str(mu)]=info
                        if trace is not None:
                            s.m.r2.csv_rows(j.OUT/f'397mm_首触与镜像参考联合_CoP5_mu{int(mu*100)}.csv',trace)
                break
    (j.OUT/'397mm_首触重优化.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
    print(result)


if __name__=='__main__':
    main()
