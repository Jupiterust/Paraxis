"""Rank coupled wheel, motor and support tradeoffs and export scenario data."""

import json

import matplotlib.pyplot as plt
import numpy as np

import optimize_footwheel_b2 as g
import search_footwheel_b as b
import support_footwheel_b2 as s


plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})


def screen_touch(data):
    result=[]
    for c in data:
        row=np.array(c['row'])
        width=next(w for w in g.WIDTHS if w>=row[15])
        limit=max(15.,abs(row[9]))
        pitch=np.unique(np.r_[np.arange(-limit,limit+1e-9,2),row[9],0])
        heights=np.unique(np.r_[np.arange(400,801,8),row[7],800.])
        events={style:list(s.first_contact_states(row,style,heights,pitch,width)) for style in ('W','A')}
        limits=[]
        for style,block in events.items():
            if len(block):
                possible=np.concatenate(block)
                # Optimistic lower bound on the sole half-length. The second foot
                # may be at most 200 mm closer and carry at most 87.5% of support.
                world_mass_shift=(possible[:,3]*2*s.WHEEL_MASS+possible[:,4]*s.AUX_MASS)/s.MASS
                limits.extend(np.maximum(abs(possible[:,2]-world_mass_shift)-.875*s.FOOT_SEPARATION-25,0))
        if len(limits):
            result.append((c,min(limits),sum(len(z) for z in events['A'])))
    return result


def nondominated(rows, values):
    matrix=np.array([[r[key] for key in values] for r in rows])
    viable=[]
    for i, row in enumerate(matrix):
        diff=matrix-row
        if not np.any(np.all(diff<=1e-8,axis=1)&np.any(diff < -1e-8,axis=1)):
            viable.append(i)
    return set(viable)


def selected_touches(prescreen):
    by_id={c['name']:(c,score,n) for c,score,n in prescreen}
    ids={'B2','B3','B5','N0049','N0302','N0512','N0460','N0249','N0194','N0087','N0455',
         'N0536','N0524','N0147'}
    for window in g.WIDTHS:
        for diameter in (150,200,300):
            part=[(c,score,n) for c,score,n in prescreen if 2*c['row'][5]<=diameter and c['row'][15]<=window]
            for sortfn in (lambda x:x[1]+abs(x[0]['row'][7]-450)*5,
                           lambda x:max(x[0]['motor']['dual']/11.16,x[0]['motor']['single']/30.47,
                                        x[0]['motor']['wheel']/11.16,x[0]['motor']['switch']/30.47),
                           lambda x:x[1]+10*x[0]['motor']['dual']):
                ids.update(c['name'] for c,*_ in sorted(part,key=sortfn)[:2])
    return [by_id[i] for i in sorted(ids) if i in by_id]


def evaluate_cases(source):
    study={}
    candidates={}
    for info,optimistic,early_caster in selected_touches(screen_touch(source)):
        name=info['name']; row=np.array(info['row']); m=info['motor']
        width=next(w for w in g.WIDTHS if w>=row[15])
        # The pre-contact lattice is run separately on any positive benchmark at fine spacing.
        t=s.assess_support(name,row,width,8,2.)
        study[name]=t
        margins=[]
        for v in ('W','A'):
            contact=t[v].get('central',{}).get('90',{}).get('margin_mm')
            if contact is not None:
                margins.append(contact)
        foot=max(margins,default=-1e3)
        candidates[name]=dict(候选=name,高度_mm=row[7],轮径_mm=2*row[5],OC_mm=row[0],OD_mm=row[1],
                    输入总长_mm=row[0]+row[1],CP_MM=row[4]*b.k.constants(row[:10])[0],
                    PE_MM=(1-row[4])*b.k.constants(row[:10])[0],PD_MM=b.k.constants(row[:10])[1],
                    角窗_deg=row[15],俯仰_deg=row[9],CW_CE=row[6],
                    首次换接足底半长90裕量_mm=foot,静态连续路径通过=False,
                    最小投影净距_mm=info['transition_min_gap'],
                    第一组和第二组站立相位_deg=f'{row[2]:.6f}/{row[3]:.6f}',
                    支撑代理需足底半长_mm=optimistic,先触辅助轮解析样点数=early_caster)
        print(name,round(foot,1),round(m['dual'],1),round(row[5]*2,1),flush=True)
    return study,candidates


def scenario_data(source, candidates):
    scenarios=[]
    for item in source:
        name=item['name']
        if name not in candidates:
            continue
        row=np.array(item['row'])
        route=b.route(row,1201)
        walk=g.walk(row)
        for mass in g.MASSES:
            for mw in g.WHEEL_MASSES:
                for central in (True,False):
                    metrics=g.motor_loads(row,route,walk,mass,mw,central=central)
                    recovery=mass-6.24-2*mw-(.25 if central else .5)
                    tests={}
                    for eta in g.EFF:
                        key=f'η{int(eta*100)}'
                        tests[f'{key}_持续利用率']=max(metrics['stand'],metrics['dual'],metrics['wheel'])/(g.RATED*eta)
                        tests[f'{key}_峰值利用率']=max(metrics['single'],metrics['switch'])/(g.CURRENT*eta)
                    scenarios.append(dict(**candidates[name],整机_kg=mass,单主轮_kg=mw,
                         辅助轮布置='中央' if central else '独立',剩余质量预算_kg=recovery,
                         持续站立_Nm=metrics['stand'],双腿足式_Nm=metrics['dual'],
                         峰值单腿足式_Nm=metrics['single'],持续轮式_Nm=metrics['wheel'],
                         同步切换载荷情景_Nm=metrics['switch'],
                         脚点025ms输出RPM=metrics['gait_speed_rpm'],
                         四秒切换输出RPM=metrics['switch_speed_rpm'],
                         电机端最大需求RPM=15*max(metrics['gait_speed_rpm'],metrics['switch_speed_rpm']),
                         主轮接地的电机转速示例RPM_1ms=60/(np.pi*row[5]*2/1000),
                         W距O点质量惯量最小_kgm2=metrics['roll_inertia_min'],
                         W距O点质量惯量最大_kgm2=metrics['roll_inertia_max'],
                         W主特征广义惯量_kgm2=metrics['sagittal_inertia_max'],
                         W对球面单电机重力矩幅值_Nm=metrics['wheel_gravity_max'],
                         W站立单电机重力矩幅值_Nm=metrics['wheel_gravity_at_stand'],
                         W轮式单电机重力矩幅值_Nm=metrics['wheel_gravity_at_roll'],
                         轮式质心_X_mm=metrics['wheel_mass_com_x'],主驱动轮承重比例=metrics['drive_load_share'],**tests))
    return scenarios


def output_plot(scenarios):
    fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained',dpi=150)
    rows=[r for r in scenarios if r['整机_kg']==20 and r['单主轮_kg']==1 and r['辅助轮布置']=='中央']
    reference={'B2','B3','B5','N0049','N0302','N0536','N0455','N0372'}
    for row in rows:
        x=row['η80_持续利用率']; y=row['η80_峰值利用率']
        axes[0].scatter(x,y,s=24,c='#136868' if row['候选'] in reference else '#8caab2')
        if row['候选'] in reference:
            axes[0].annotate(row['候选'],(x,y),xytext=(3,3),textcoords='offset points',fontsize=7)
    axes[0].axvline(1,color='#bc5538',ls='--'); axes[0].axhline(1,color='#bc5538',ls='--')
    axes[0].set(title='20 kg、1 kg/轮、假设 η=0.80',xlabel='单电机持续力矩利用率',ylabel='单电机峰值力矩利用率')
    for n in ('B2','B3','B5','N0049','N0302','N0536'):
        sel=[r for r in scenarios if r['候选']==n and r['整机_kg']==20 and r['辅助轮布置']=='中央']
        if sel:
            axes[1].plot([r['单主轮_kg'] for r in sel],[r['W距O点质量惯量最大_kgm2'] for r in sel],'.-',label=n)
    axes[1].set(title='轮组质量与绕 O 的最大点质量惯量',xlabel='单主轮总成质量（kg）',ylabel='最大 m |OW|²（kg·m²）')
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=.2)
    fig.savefig(g.OUT/'第二轮_力矩与惯量.png',facecolor='white')
    plt.close(fig)


def supplementary_approaches(source, study):
    results={}
    for item in source:
        name=item['name']
        if name not in ('N0372','N0177','N0169'):
            continue
        row=np.array(item['row'])
        sample=study[name]['W']['central']['90']
        case=s.planted_approach(row,sample['state'],40,True,90)
        if case['connected']:
            data=np.asarray(case['data'])
            case['planar_torque_peak_Nm']=float(s.approach_motor(row,data,True,90).max())
        results[name]=case
    (g.OUT/'小轮候选_双脚接地靠近路径.json').write_text(json.dumps(results,ensure_ascii=False,indent=2),'utf-8')


def main():
    raw=json.loads((g.OUT/'几何与快速力矩筛选.json').read_text('utf-8'))
    source=[x for x in raw if abs(x['row'][7]-450)<5 or x['name'][0]=='B']
    study,candidates=evaluate_cases(source)
    (g.OUT/'候选首触与支撑.json').write_text(json.dumps(study,ensure_ascii=False,indent=2),'utf-8')
    supplementary_approaches(source,study)
    scenarios=scenario_data(source,candidates)
    base=[x for x in scenarios if x['整机_kg']==20 and x['辅助轮布置']=='中央' and x['单主轮_kg']<=1.5]
    objectives=('η80_持续利用率','η80_峰值利用率','输入总长_mm','角窗_deg','电机端最大需求RPM',
                'W距O点质量惯量最大_kgm2','单主轮_kg','负首触裕量','负投影净距')
    enriched=[dict(x,负首触裕量=-x['首次换接足底半长90裕量_mm'],负投影净距=-x['最小投影净距_mm']) for x in base]
    indices=nondominated(enriched,objectives)
    out=[dict(row,采样Pareto非支配=True) for i,row in enumerate(base) if i in indices]
    g.csv_rows(g.OUT/'第二轮_全质量与力矩工况.csv',scenarios)
    g.csv_rows(g.OUT/'第二轮_Pareto候选.csv',out)
    rated=[row for row in out if row['η80_持续利用率']<=1 and row['η80_峰值利用率']<=1]
    g.csv_rows(g.OUT/'第二轮_Pareto_基准力矩通过.csv',rated)
    output_plot(scenarios)
    print('Pareto',len(out),'scenarios',len(scenarios),flush=True)


if __name__ == '__main__':
    main()
