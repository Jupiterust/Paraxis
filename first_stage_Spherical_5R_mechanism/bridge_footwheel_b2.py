"""Try to join a checked first main-wheel touch to caster and opposite-wheel touch."""

import json

import numpy as np

import optimize_footwheel_b2 as g
import search_footwheel as k
import search_footwheel_b as b
import support_footwheel_b2 as s


def bridge(row,start,end,sole=90.,samples=121):
    t=np.linspace(0,1,samples)
    left_angles=start[5:7]+t[:,None]*(end[:2]-start[5:7])
    pars=np.broadcast_to(row[:13],(len(t),13))
    left,ok_left=k.forward(pars[:,:10],left_angles)
    direction=left[-1]-left[0]
    body=np.unwrap(np.arctan2(direction[:,1],direction[:,0]))
    world_start=body[0]+np.deg2rad(start[1])
    world_end=body[-1]+np.deg2rad(end[2])
    pitch=np.rad2deg(world_start+t*(world_end-world_start)-body)
    l=b.evaluate(pars,left,pitch)
    h=l['H_w']
    rx=start[3]+t*(end[3]-start[3])+end[4]*4*t*(1-t)
    re=k.rotate(np.column_stack((rx,50-h)),-pitch)
    right,ok_right=k.inverse(pars[:,:10],re)
    r=b.evaluate(pars,right,pitch)
    right_angles=np.stack((k.azimuth(right[0]),k.azimuth(right[1])),axis=1)
    if not (ok_left.all() and ok_right.all() and (abs(pitch)<=max(15.,abs(row[9]))+1e-7).all()
            and k.arm_margin(right_angles).max()<=40+1e-7
            and k.arm_margin(left_angles).max()<=40+1e-7):
        return None
    if max((l['H']-h).max(),(r['H']-h).max())>1e-6:
        return None
    clearance=float(min(l['min_clear'].min(),r['min_clear'].min()))
    if clearance<0 or min(l['transmission'].min(),r['transmission'].min())<1 or r['wheel_gap'][-1]>1e-5:
        return None
    w0=l['world'][-1][:,0]; w1=r['world'][-1][:,0]
    a0=l['caster'][:,0]
    xc=(s.WHEEL_MASS*(w0+w1)+s.AUX_MASS*a0)/s.MASS
    lo=w0+np.minimum((rx-sole-w0)*(2/9),(rx-sole-w0)*(6/7))
    hi=w0+np.maximum((rx+sole-w0)*(2/9),(rx+sole-w0)*(6/7))
    x_adjust=np.clip((lo+hi)/2,xc-25,xc+25)
    margin=np.minimum(x_adjust-lo,hi-x_adjust)
    return dict(margin_mm=float(margin.min()),clearance_mm=clearance,
                data=np.column_stack((t,h,pitch,rx,*left_angles.T,*right_angles.T,l['caster_gap'],
                                      r['wheel_gap'],margin)).tolist())


def run(row,data):
    start=np.array(data['data'][-1])
    pitch_limit=max(15.,abs(row[9]))
    hs=np.arange(385.,521.,4.)
    ps=np.r_[np.arange(-pitch_limit,pitch_limit,1.),row[9]]
    states={tag:np.concatenate(list(s.first_contact_states(row,tag,hs,ps,40))) for tag in ('W','WA')}
    right_on={}
    for r in states['W']:
        right_on.setdefault(tuple(r[:2]),[]).append(r)
    available=[]
    for left in states['WA']:
        for right in right_on.get(tuple(left[:2]),[]):
            available.append((left,right))
    ideas=[]
    for left,right in available:
        for boost in range(-120,121,30):
            end=[*left[7:],left[1],right[2],boost]
            result=bridge(row,start,end,90.,61)
            if result is not None:
                ideas.append((result['margin_mm'],end))
    best=None
    for _,end in sorted(ideas,reverse=True)[:10]:
        result=bridge(row,start,end,90.,481)
        if result is not None and (best is None or result['margin_mm']>best['margin_mm']):
            best=result
    return dict(terminal_pairs=len(available),interpolation_samples=len(available)*9,
                branch_valid_sweeps=len(ideas),best=best)


def main():
    base=json.loads((g.OUT/'几何与快速力矩筛选.json').read_text('utf-8'))
    approaches=json.loads((g.OUT/'小轮候选_双脚接地靠近路径.json').read_text('utf-8'))
    study={}
    for name,approach in approaches.items():
        if approach['connected']:
            row=np.array(next(x['row'] for x in base if x['name']==name))
            study[name]=run(row,approach)
            result=study[name]
            print(name,result['terminal_pairs'],result['branch_valid_sweeps'],
                  result['best']['margin_mm'] if result['best'] else None,flush=True)
    (g.OUT/'小轮候选_落轮至辅助轮桥接.json').write_text(json.dumps(study,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
