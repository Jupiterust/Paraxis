"""Compare minimum footprint, passive spring and 450 mm path cases."""

import json

import numpy as np

import paraxis_foot_requirements as f


def solve_at_height(d,trials):
    seeds=f.select_trace(d,[i for i in trials if i[2]>=.445],limit=45,reserve=.003)
    cases=[]
    for _,shape in seeds[:5]:
        exact=f.tighter_screen(d,shape)
        init=f.prepared_trace(d,exact)
        result=f.replay_prepared(init,.09,0.,cap=20.,reserve=.003)
        if result:
            cases.append((f.stats(result)['pitch_peak_Nm'],exact,init,result))
    return min(cases,key=lambda i:i[0]) if cases else None


def dense_sizing(init):
    # Search the sagittal rear and forward extents subject to the same edge-inset.
    short=init[::8]+[init[-1]]*2
    candidates=[]
    for length in (45.,50.,55.,60.,65.,70.,80.,90.,100.,110.,120.,130.,145.,160.,180.):
        h=length/2000
        for rear in np.arange(8,length-7,5):
            offset=h-rear/1000
            a=f.contact_lp(init[-1],'F2',h,offset,20.,wheel_force=(0.,0.),reserve=.003)
            b=f.contact_lp(init[-1],'F2',h,offset,20.,wheel_force=(f.TARGET,0.),reserve=.003)
            if a is None or b is None:
                continue
            good=[]
            for state in short[:-2]:
                result=f.contact_lp(state,'F2',h,offset,20.,wheel_force=(0.,0.),reserve=.003)
                if result is None:
                    break
                good.append(result)
            if len(good)==len(short)-2:
                candidates.append((max(a['load_max'],b['load_max'],*(e['load_max'] for e in good)),length,rear,offset))
    co=[]
    for length in sorted(set(z[1] for z in candidates)):
        choices=sorted(z for z in candidates if z[1]==length)
        for _,length,rear,offset in choices[:2]:
            ran=f.replay_prepared(init,length/2000,offset,cap=20.,reserve=.003)
            if ran:
                met=f.stats(ran)
                co.append(dict(length_mm=length,rear_mm=rear,front_mm=length-rear,offset_mm=offset*1000,
                             pitch_Nm=met['pitch_peak_Nm'],cop_limits_mm=met['cop_x_limits_from_E_mm']))
                break
    return co


def spring_case(init,path,offset=0.,max_neutral_deg=None):
    cap=None if max_neutral_deg is None else np.deg2rad(max_neutral_deg)
    spring=f.spring_feasible(init,offset=offset,one_spring=True,max_neutral_abs=cap)
    if spring['feasible']:
        report=f.replay_prepared(init,.09,offset,cap=20.,reserve=.003,spring=spring['coefficients'])
        if report:
            f.write_csv(path,report)
            a,b=spring['coefficients']
            spring.update(dense=f.stats(report),sole_center_from_E_mm=offset*1000,
                          reference_neutral_deg=float(np.rad2deg(-b/a)) if a else None)
    return spring


def pitch_compare(init):
    cases={}
    for model,cap in [('F0',0.),('F1',0.),*(('F2',x) for x in f.CAPS[1:])]:
        passes=[]
        for i,state in enumerate(init):
            x=f.contact_lp(state,model,.09,0.,cap,wheel_force=(0.,0.),reserve=.003)
            if x:
                passes.append(i)
        full=f.replay_prepared(init,.09,0.,model,cap,reserve=.003)
        cases[f'{model}_{cap}']=dict(approach_passes=len(passes),total=len(init),full=f.stats(full))
    return cases


def alternative_motor_margin(init):
    out=[]
    for bound in (11.16,10.5,10.0,9.5,9.0,8.5):
        needs=[]
        for state,load in [(s,0.) for s in init[::8]]+[(init[-1],0.),(init[-1],f.TARGET)]:
            t=f.contact_lp(state,'F2',.09,0.,20.,wheel_force=(load,0.),reserve=.003,
                           eta=.8*bound/11.16)
            if t is None:
                break
            needs.append(t['load_max'])
        out.append(dict(joint_limit_Nm=bound,passed_samples=len(needs),required_ankle_Nm=max(needs,default=None)))
    return out


def width_sensitivity(init,half,offset):
    results=[]
    for width in (45,55,65,75,85,100,120):
        row=f.replay_prepared(init,half,offset,cap=20.,reserve=.003,half_width=width/2000)
        stats=f.stats(row)
        results.append(dict(sole_width_mm=width,feasible=row is not None,
                            pitch_peak_Nm=stats['pitch_peak_Nm'] if stats else None,
                            ankle_xyz_abs_max_Nm=stats['ankle_xyz_abs_max_Nm'] if stats else None))
    return results


def neg_witness(d,trials):
    best=[]
    for shape in trials[:40]:
        q,h,x,pitch,_,_=f.expand(d,shape,161)
        prepared=[f.prepare(d,a,b) for a,b in zip(q,pitch)]
        dist=abs(np.array([s['com'][0]-s['xyz'][:,3,0].mean() for s in prepared]))
        lower=[min(s['xyz'][:,3,0])-s['com'][0] for s in prepared]
        best.append((abs(dist[-1]),prepared,h,lower))
    _,prep,h,lower=min(best,key=lambda u:u[0])
    rows=[]
    for i,(s,height,x) in enumerate(zip(prep,h,lower)):
        w=s['gap'][:,1]+height
        a=s['gap'][:,2]+height
        l=f.contact_lp(s,'F2',.09,0.,20.,wheel_force=(0.,0.),reserve=.003)
        row=dict(progress=i/160,O_mm=height*1000,L_deg=np.rad2deg(s['angle'][0]),R_deg=np.rad2deg(s['angle'][1]),
                 L_main_gap_mm=w[0]*1000,R_main_gap_mm=w[1]*1000,L_aux_gap_mm=a[0]*1000,R_aux_gap_mm=a[1]*1000,
                 required_rearward_support_mm=1000*max(x,0.),lower_pitch_Nm=max(x,0.)*f.MASS*f.m.G/2,
                 feasible=l is not None)
        for lside,side in enumerate(('L','R')):
            for n in range(3):
                row[f'{side}_ankle_{n+1}_Nm']=l['ankle'][lside,n] if l else ''
                row[f'{side}_sole_F{n+1}_N']=l['force'][lside,0,n] if l else ''
            row[f'{side}_CoP_x_mm']=l['cop'][lside,0]*1000 if l else ''
            row[f'{side}_CoP_y_mm']=l['cop'][lside,1]*1000 if l else ''
        rows.append(row)
    f.m.r2.csv_rows(f.OUT/'N0524-200_无解路径诊断.csv',rows)
    return dict(feasible_samples=sum(x['feasible'] for x in rows),
                terminal=rows[-1])


def main():
    data=f.designs()
    primary=json.loads((f.OUT/'脚掌需求数值结果.json').read_text('utf-8'))
    d=data['N0372']
    shape=primary['N0372']['profile']
    init=f.prepared_trace(d,shape)
    sol=f.replay_prepared(init,.09,0.,cap=20.,reserve=.003)
    search=json.loads((f.OUT/'N0372_路径种子.json').read_text('utf-8'))
    near=solve_at_height(d,search)
    report=dict(spring_397=spring_case(init,f.OUT/'N0372_397mm_扭簧载荷.csv'),
                refined_size_397=dense_sizing(init),models_397=pitch_compare(init),
                joint_margin=alternative_motor_margin(init),width_397=width_sensitivity(init,.09,0.))
    save_shortest(report['refined_size_397'],init,397)
    if near:
        peak,profile,init,sol=near
        f.write_csv(f.OUT/'N0372_450mm_脚掌载荷.csv',sol)
        report.update(comparison_450=f.stats(sol),profile_450=profile,models_450=pitch_compare(init),
                      refined_size_450=dense_sizing(init),
                      spring_450=spring_case(init,f.OUT/'N0372_450mm_扭簧载荷.csv'),
                      lock_450=f.lock_comparison(init,.09,0.),width_450=width_sensitivity(init,.09,0.))
        report['spring_450_shifted']=spring_case(init,f.OUT/'N0372_450mm_后置足底扭簧载荷.csv',
                                               offset=-.06,max_neutral_deg=90.)
        save_shortest(report['refined_size_450'],init,450)
    bad=json.loads((f.OUT/'N0524-200_路径种子.json').read_text('utf-8'))
    report['N0524_bounds']=f.relaxed_endpoints(data['N0524-200'],bad)
    report['N0524_witness']=neg_witness(data['N0524-200'],bad)
    (f.OUT/'脚掌模型_偏置与被动件复核.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')
    print({k:v for k,v in report.items() if k not in ('models_397','models_450')},flush=True)


def save_shortest(sizes,init,height):
    minimum=sizes[0]
    out=f.replay_prepared(init,minimum['length_mm']/2000,minimum['offset_mm']/1000,cap=20.,reserve=.003)
    f.write_csv(f.OUT/f'N0372_{height}mm_最短足底样本.csv',out)


if __name__=='__main__':
    main()
