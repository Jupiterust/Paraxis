"""Make the round-four plots, candidate playback, and independent checks."""

import csv
import hashlib
import json
import platform

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
import numpy as np
from PIL import __version__ as pillow_version
import scipy

import paraxis_round4_lateral as l
import paraxis_round4_support as s
import paraxis_round4_joint as j
import render_paraxis_staged as staged_render
from paraxis_round4_preparation import solve_one, geometric_reverse


def read(name):
    return json.loads((l.OUT/name).read_text('utf-8'))


def csv_read(name):
    with (l.OUT/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def vals(rows, key):
    return np.array([float(r[key]) if r[key] not in ('',None) else np.nan for r in rows])


def save(fig, name):
    fig.tight_layout()
    fig.savefig(l.OUT/name,dpi=150,bbox_inches='tight')
    plt.close(fig)


def workspace():
    rows = csv_read('P0_三维质心域.csv')
    f=plt.figure(figsize=(13,5))
    ax=f.add_subplot(121,projection='3d')
    cb=ax.scatter(vals(rows,'X_mm'),vals(rows,'Y_mm'),vals(rows,'Z_mm'),c=vals(rows,'theta_deg'),
                  s=2,alpha=.24,cmap='viridis',linewidths=0)
    ax.set(xlabel='World X (mm)',ylabel='World Y (mm)',zlabel='COM Z (mm)',title='Sampled anchor-constrained workspace')
    f.colorbar(cb,ax=ax,label='Theta half-window (deg)',shrink=.7)
    ax=f.add_subplot(122)
    replay=csv_read('横向_0_加密错步准备.csv')
    ax.plot(vals(replay,'comX_mm'),vals(replay,'comY_mm'),color='#8c7ac0',label='Candidate COM trajectory')
    for y in (-200,200):
        ax.add_patch(plt.Rectangle((-87,y-47),174,94,facecolor='#e0e9e4',edgecolor='#4a7b61'))
    valid=np.array([r['kinematic_valid']=='True' for r in replay])
    ax.scatter(vals(replay,'comX_mm')[valid],vals(replay,'comY_mm')[valid],s=10,c='#414964',label='Sample with geometry pass')
    ax.set(xlabel='World X (mm)',ylabel='World Y (mm)',ylim=(-265,265),xlim=(-110,110),title='400 mm track, stance anchored')
    ax.set_aspect('equal')
    ax.legend(loc='center left',fontsize=8)
    save(f,'P0_三维质心与单足投影.png')


def layer_plots():
    raw=read('P0_单足最小电机与提前支持.json')
    f,ax=plt.subplots(1,2,figsize=(12,4.8))
    options=raw['singles']
    position=np.arange(len(options))
    motor=[a['result'].get('motor_min_Nm',np.nan) for a in options]
    values=[f"{a['track']*1000:.0f}/{a['width']*1000:.0f}/{a['theta']:.0f}/{a['height']*1000:.0f}" for a in options]
    ax[0].bar(position,motor,color='#375d80')
    ax[0].axhline(11.16,color='#a83a40',ls='--',label='Continuous reference')
    ax[0].set(xticks=position,xticklabels=values,ylabel='Minimized peak motor torque (N·m)',
              xlabel='Track / sole width / theta half-window / height (mm / mm / deg / mm)')
    ax[0].tick_params(axis='x',labelrotation=38)
    ax[0].legend()
    for typ,label in [('W','Main wheel'),('A','Caster')]:
        r=[x for x in raw['alternate'] if x['kind']==typ and x['best_gap_mm'] is not None]
        ax[1].plot([v['height_mm'] for v in r],[v['best_gap_mm'] for v in r],'o-',label=label)
    ax[1].axhline(0,color='#a83a40',ls='--')
    ax[1].set(xlabel='Body height (mm)',ylabel='Lowest ground gap found (mm)',title='Feet fixed and parallel')
    ax[1].legend()
    save(f,'P0_单足力矩与轮组首触.png')


def stage_plot():
    rows=csv_read('397mm_联合力分配_dense.csv')
    x=vals(rows,'step')
    f,axs=plt.subplots(4,1,figsize=(13,11),sharex=True)
    for leg in 'LR':
        for name in 'EWA':
            axs[0].plot(x,vals(rows,leg+name+'_Fz_N'),label=leg+name)
        axs[3].plot(x,vals(rows,leg+'_clearance_mm'),label='Foot '+leg)
        axs[3].plot(x,vals(rows,leg+'_wheel_gap_mm'),label='Wheel '+leg,alpha=.65)
    axs[0].set_ylabel('Normal force (N)')
    axs[0].legend(ncol=6)
    for i in range(1,9):
        axs[1].plot(x,vals(rows,f'M{i}_Nm'),label=f'M{i}',linewidth=.85)
    for y in (-11.16,11.16):
        axs[1].axhline(y,c='#883844',ls='--',lw=.8)
    axs[1].set_ylabel('Motor torque (N·m)')
    axs[1].legend(ncol=8)
    axs[2].plot(x,vals(rows,'loaded_sole_min_CoP_mm'),label='CoP edge distance',c='#356083')
    axs[2].plot(x,vals(rows,'geometric_support_margin_mm'),label='Geometric support margin',c='#4a7b61')
    axs[2].set_ylabel('Distance (mm)')
    twin=axs[2].twinx()
    twin.plot(x,vals(rows,'friction_use'),label='Friction utilization',c='#ae5735',alpha=.8)
    twin.set_ylabel('Friction utilization')
    lines=axs[2].lines+twin.lines
    axs[2].legend(lines,[x.get_label() for x in lines],loc='upper right')
    axs[3].set(xlabel='Densified quasi-static sample',ylabel='Ground gap (mm)')
    axs[3].legend(ncol=4)
    for ax in axs:
        ax.grid(alpha=.2)
        for a,b in zip(rows,rows[1:]):
            if a['stage']!=b['stage']:
                ax.axvline(float(b['step']),color='.65',lw=.7,alpha=.5)
    save(f,'397mm_联合接触_力矩_净空曲线.png')


def angular_mapping():
    rows=[]
    for group in (0,1):
        for theta in np.arange(-15,16,5):
            for phi in np.arange(-30,31,5):
                q=np.deg2rad([[20.,90.],[-20.,90.]])
                q[group]+=np.deg2rad([phi,theta])
                xy,_,ok=l.s.m.leg_geometry(l.D,q)
                motors,reg=l.spherical(q)
                rows.append(dict(group=group+1,theta_offset_deg=int(theta),phi_offset_deg=int(phi),
                    E_X_mm=1000*xy[3,0],E_Y_mm=1000*xy[3,1],E_Z_mm=1000*xy[3,2],
                    valid_under_math_40=bool(ok and reg and abs(motors).max()<=np.deg2rad(40))))
    l.s.m.r2.csv_rows(l.OUT/'P0_球面输出到足端映射.csv',rows)


def replay():
    baseline=np.array(read('P0_姿态与敏感性.json')[0]['pose'])
    path,g,valid=s.projected_path(l.Scenario(),baseline)
    sols=csv_read('横向_0_加密错步准备.csv')
    xy=g['points']*1000
    cm=g['com']*1000
    f,ax=plt.subplots(figsize=(6.5,5.6))
    for y in (-200,200):
        ax.add_patch(plt.Rectangle((y-50,-15),100,15,color='#4a7b61',alpha=.4))
    def draw(i):
        ax.lines.clear() if hasattr(ax.lines,'clear') else [a.remove() for a in list(ax.lines)]
        for leg,col in enumerate(('#3a6f9b','#ba633d')):
            O=g['hip'][i,leg]*1000
            legs=np.vstack((O,xy[i,leg,:4]))
            for seq in ([0,1,3,4],[0,2,3]):
                ar=legs[seq]
                ax.plot(ar[:,1],ar[:,2],'o-',markersize=4,c=col)
        ax.plot(cm[i,1],cm[i,2],'D',c='#33302c')
        ax.plot([cm[i,1]]*2,[0,cm[i,2]],'--',c='.45')
        a=sols[i]['C_leftFoot_N']
        flag='passes motor-constrained force at this frame' if a else 'failed / unverified frame'
        ax.set(xlim=(-340,410),ylim=(-25,880),xlabel='World lateral Y (mm)',ylabel='World Z (mm)',
               title=f'Anchored preparation candidate · {i:03d} · {flag}')
        return ax.lines
    movie=FuncAnimation(f,draw,frames=np.unique(np.r_[np.arange(0,len(path),3),len(path)-1]),interval=105)
    movie.save(l.OUT/'P0_平齐站姿横移候选回放.gif',writer=PillowWriter(fps=9),dpi=95)
    plt.close(f)


def verify():
    baseline=read('P0_姿态与敏感性.json')[0]
    sc=l.Scenario()
    x=np.asarray(baseline['pose'])
    g=l.geometry(x,sc)
    st=s.static_state(g,sc)
    dx=g['points'][0,:,3]-l.anchors(sc)
    endpoint=s.support(st,sc,level='B',normal=(0.,None),want=None)
    torque,_=solve_one(sc,x)
    angular=read('P0_单足最小电机与提前支持.json')
    opt=angular['singles'][0]['result']
    reduced_window, x2=geometric_reverse(sc,x,(.25,.5,1.,1.5,2.,3.,4.,5.))
    csvrows=csv_read('397mm_联合力分配_dense.csv')
    fz=np.column_stack([vals(csvrows,leg+name+'_Fz_N') for leg in 'LR' for name in 'EWA'])
    dx=np.max(abs(dx))
    t_err=np.max(abs(torque-endpoint['torque']))
    t_sum=max(np.max(abs(vals(csvrows,f'M{i}_Nm')-sum(vals(csvrows,f'M{i}_{k}_Nm')
                   for k in ('contact','elastic','gravity','stop')))) for i in range(1,9))
    b_err=np.max(abs(fz.sum(axis=1)-15*l.s.m.G))
    lateral=0.
    wheel_drive=0.
    for a in 'LR':
        y=vals(csvrows,a+'_wheel_lateral_mm')
        active=np.array(['W' in r[a+'_mode'] for r in csvrows])
        lateral=max(lateral,np.max(abs(np.diff(y)[active[:-1]&active[1:]])))
        wheel_drive=max(wheel_drive,np.max(abs(vals(csvrows,a+'_drive_Nm'))))
    old=read('397mm_联合力分配与鲁棒性.json')['original_sha256']
    hashes={n:hashlib.sha256((j.s.OUT/n).read_bytes()).hexdigest()==digest for n,digest in old.items()}
    assert dx<2e-7 and t_err<1e-7 and t_sum<1e-8 and b_err<1e-7 and all(hashes.values())
    config=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                matplotlib=matplotlib.__version__,Pillow=pillow_version,lateral_sobol_seed=l.SEED,
                lateral_samples=8194,preparation_sobol_seed=821,preparation_samples=2048,
                N0372=l.D.lengths.tolist(),nominal_track_mm=400,nominal_mass_kg=15,
                variables={'units':'x/y m, roll/pitch/yaw and two leg-plane twists rad','bounds':l.LIMITS.tolist()},
                stop_reference_continuous_Nm=11.16,short_reference_Nm=30.47)
    result=dict(anchor_max_residual_m=dx,static_motor_independent_max_diff_Nm=t_err,motor_sum_max_residual_Nm=t_sum,
                normal_equilibrium_residual_N=b_err,maximum_loaded_wheel_axle_torque_Nm=wheel_drive,
                stored_wheel_step_lateral_max_mm=lateral,original_input_hashes_pass=hashes,
                geometric_theta_half_window_found_deg=reduced_window,
                geometric_theta_example=x2.tolist(),baseline_refined_endpoint=opt['motor_min_Nm'])
    (l.OUT/'第四轮_运行配置.json').write_text(json.dumps(config,ensure_ascii=False,indent=2),'utf-8')
    (l.OUT/'第四轮_独立复算.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
    print(result)


def reference_transmission():
    rows,sole,cx=j.records()
    original=csv_read('397mm_联合力分配_base.csv')
    output=[]
    for i,(r,sol) in enumerate(zip(rows,original)):
        st=r['config']
        oc,_=j.s.reference(st,j.s.Elastic(1.,0.,0.,1.))
        law=r['law'] if isinstance(r['law'],tuple) else (r['law'],)*2
        for leg,e in enumerate(law):
            arm_slope=0.
            if e.schedule_gain:
                a=oc[leg] if e.schedule_source=='OC' else st['angle'][leg]
                if not e.trigger_world:
                    a-=st['pitch']
                z=np.clip((a-e.schedule_start)/e.schedule_width,0.,1.)
                arm_slope=6*z*(1-z)*e.schedule_gain/e.schedule_width
            foot=vals([sol],'LR'[leg]+'_spring_Nm')[0]
            output.append(dict(step=i,stage=r['tag'],leg='LR'[leg],spring_torque_Nm=foot,
                               reference_cam_slope_rad_per_rad=arm_slope,
                               reference_cam_input_torque_Nm=foot*arm_slope))
    l.s.m.r2.csv_rows(l.OUT/'P1_参考传动端虚功载荷.csv',output)
    maximum=max(output,key=lambda a:abs(a['reference_cam_input_torque_Nm']))
    print('Maximum reference transmission',maximum)


def low_torque_frontier():
    cases=read('P0_单足最小电机与提前支持.json')['singles']
    dims=lambda y: (y['result'].get('motor_min_Nm',np.inf),abs(.40-y['track']),
                    abs(.10-y['width']),max(0.,y['theta']-5.),abs(.80-y['height']))
    front=[]
    for y in cases:
        coord=np.array(dims(y))
        keep=not any(np.all(np.array(dims(x))<=coord) and np.any(np.array(dims(x))<coord) for x in cases)
        front.append(dict(ball_track_mm=1000*y['track'],foot_width_mm=1000*y['width'],
                          theta_window_deg=y['theta'],height_mm=1000*y['height'],
                          minimized_peak_Nm=coord[0],excess_continuous_Nm=coord[0]-11.16,
                          nondominated_within_tested_set=keep))
    l.s.m.r2.csv_rows(l.OUT/'P0_结构改变量与力矩_Pareto.csv',front)


def velocity_scale():
    rows=csv_read('397mm_联合力分配_dense.csv')
    angles=np.column_stack([vals(rows,f'M{i}_angle_rel_deg') for i in range(1,9)])
    stage=np.array([r['stage'] for r in rows])
    record=[]
    for i,(a,b) in enumerate(zip(angles,angles[1:])):
        record.append(dict(from_sample=i,to_sample=i+1,stage=stage[i],
                           stage_boundary=bool(stage[i]!=stage[i+1]),
                           **{f'M{k+1}_delta_deg':b[k]-a[k] for k in range(8)}))
    l.s.m.r2.csv_rows(l.OUT/'397mm_主动角相邻增量_用于时间参数化.csv',record)


def adjusted_replay():
    from itertools import groupby

    rows=csv_read('397mm_首触与镜像参考联合_CoP5_mu45.csv')
    stages={'approach':'错步站姿至首轮加载','unload_L':'左脚卸载','lift_L':'左脚抬离及辅轮接地',
            'touch_R':'右主轮接地','unload_R':'右脚卸载','roll':'左辅轮与双主轮支撑',
            'right_aux_zero':'右辅轮零载接地','right_aux_ramp':'四轮支撑'}
    items=[]
    for key,group in groupby(rows,key=lambda r:r['stage']):
        data=[]
        for r in group:
            v=dict(r,O_mm=r['height_mm'])
            for leg in 'LR':
                v[f'pose_{leg}_deg']=r[f'{leg}_foot_world_deg']
                for typ,name in zip('EWA',('foot','wheel','aux')):
                    v[f'{leg}_{name}_N']=r[f'{leg}{typ}_Fz_N']
            data.append(v)
        items.append((stages[key],data))
    staged_render.animation(items,l.OUT/'394mm_局部改进正逆回放.gif',title='N0372 · 394 mm 首触校核')


def verify_adjusted():
    rows=csv_read('397mm_首触与镜像参考联合_CoP5_mu45.csv')
    spreads=[]
    residuals=[]
    for a in rows:
        q=np.deg2rad([[[float(a[f'q_{leg}{g+1}']),float(a[f'theta_{leg}{g+1}_deg'])]
                       for g in range(2)] for leg in 'LR'])
        st=j.s.prepare(j.p.d,q,np.deg2rad(float(a['pitch_deg'])))
        if 'E' in a['L_mode'] and 'E' in a['R_mode']:
            xy=st['xyz'][:,3,:2]
            spreads.append(xy[0]-xy[1])
        for leg, name in enumerate('LR'):
            if 'W' in a[name+'_mode']:
                residuals.append(abs(1000*st['w'][leg,2]+float(a['height_mm'])))
            if 'E' in a[name+'_mode']:
                residuals.append(abs(1000*st['xyz'][leg,3,2]+float(a['height_mm'])-50.))
    f=np.stack([np.column_stack([vals(rows,leg+c+'_F'+axis+'_N') for axis in 'xyz'])
                for leg in 'LR' for c in 'EWA'],axis=1)
    dtau=np.max(abs(np.diff(f,axis=0)))
    record=dict(max_contact_height_residual_mm=max(residuals),
                max_dual_foot_spread_drift_mm=float(1000*np.ptp(spreads,axis=0).max()),
                max_contact_component_delta_N=dtau,terminal_foot_clearance_mm=
                [float(rows[-1][leg+'_clearance_mm']) for leg in 'LR'])
    assert record['max_dual_foot_spread_drift_mm']<.002 and dtau<2.500001
    name=l.OUT/'第四轮_独立复算.json'
    output=json.loads(name.read_text('utf-8'))
    output['adjusted_394']=record
    name.write_text(json.dumps(output,ensure_ascii=False,indent=2),'utf-8')
    print(record)


if __name__=='__main__':
    workspace()
    layer_plots()
    stage_plot()
    angular_mapping()
    replay()
    verify()
    reference_transmission()
    low_torque_frontier()
    velocity_scale()
    adjusted_replay()
    verify_adjusted()
