"""Locally refine scheme B, select contrasting candidates, and export verified routes."""

import csv
import json

import numpy as np
from scipy.stats import qmc

import search_footwheel as k
import search_footwheel_b as b
from screen_planar_stance import foot_jacobian, norm


def seeds(data):
    length=data[:,0]+data[:,1]
    tilt=abs(data[:,8]); h=abs(data[:,7]-450)
    pick=[]
    for criteria in (data[:,15], length+5*data[:,15], h+0.3*data[:,15],
                     -data[:,16]+data[:,15], 2*data[:,15]+tilt,
                     h+data[:,15]+50*abs(data[:,17]-.70),
                     data[:,15]-data[:,19]*.17,abs(data[:,6]-.35)*25+data[:,15]):
        ordered=np.argsort(criteria)
        pick.extend(ordered[:3])
    return data[list(dict.fromkeys(pick))]


def refine(center, delta, power, seed):
    noise=2*qmc.Sobol(12,scramble=True,seed=seed).random_base2(power)-1
    parts=[]
    for i,row in enumerate(center):
        design=np.clip(row[:12]+noise*delta,b.BOUNDS[:,0],b.BOUNDS[:,1])
        if i%4==0:
            design[:,7]=450
        parts.append(design)
    design=np.concatenate(parts)
    result,counts=b.screen(design)
    return result,dict(seed=seed,centers=len(center),samples=len(design),offset_half_width=delta.tolist(),
                       counts=counts.tolist())


def matrices(row, ev):
    c,d,p,_=ev['pose']
    j=foot_jacobian(c,d,p,np.full(len(c),row[4]))
    j_c=np.zeros_like(j)
    j_c[:,:,0]=np.stack((-c[:,1],c[:,0]),axis=-1)
    w=j*row[6]+(1-row[6])*j_c
    ce,*_=k.constants(row[:10])
    j_u=(j-j_c)/ce
    j_n=np.stack((-j_u[:,1],j_u[:,0]),axis=1)
    caster=j_c+row[10]*j_u+row[12]*j_n
    return [np.stack([k.rotate(v[:,:,i],ev['pitch']) for i in range(2)],axis=-1)
            for v in (j,w,caster)]


def route_metrics(row, ev):
    j_e,j_w,j_a=matrices(row,ev)
    foot=ev['contacts'][:,0]; wheeled=~foot
    active_j=np.where(foot[:,None,None],j_e,j_w)
    sv=np.linalg.svd(active_j,compute_uv=False)
    no_rank_loss=True
    for matrix, mask in ((j_e,foot),(j_w,wheeled)):
        det=np.linalg.det(matrix[mask]); no_rank_loss &= bool(len(det) and abs(det).min()>1e-6 and
                                                         (det.min()>0 or det.max()<0))
    w=ev['world'][-1]; a=ev['caster']
    code=ev['contacts']@np.array([4,2,1])
    transitions=np.r_[True,code[1:]!=code[:-1]]
    start_wheel=int(np.flatnonzero(ev['H_w']>=ev['H_e']-1e-8)[0])
    forced_height=np.maximum(ev['H_e'],ev['H_w'])
    # A vertical adjustment can establish caster contact during the wheel-supported segment.
    segment=slice(start_wheel,None)
    offset=ev['H_a'][segment]-forced_height[segment]
    margin,share=b.wheel_support(w[segment],a[segment])
    candidate_height=forced_height[segment]
    a_deployed=a[segment].copy(); a_deployed[:,1]+=offset
    wheel_distance=norm(w[segment]-a_deployed)-row[5]-row[11]
    world_c,world_d,world_p,world_e,_=ev['world']
    caster_body_clear=np.minimum.reduce((norm(a_deployed)-k.MOTOR_RADIUS-row[11],
                                         norm(a_deployed-world_e[segment])-k.FOOT_RADIUS-row[11],
                                         k.segment_radius(world_d[segment]-a_deployed,
                                                          world_p[segment]-a_deployed)-row[11]-k.LINK_RADIUS,
                                         wheel_distance))
    foot_x=ev['world'][3][:start_wheel+1,0]
    sole_edge=int(np.flatnonzero(abs(foot_x)>=50)[0]) if np.any(abs(foot_x)>=50) else start_wheel
    sole_stroke=ev['H_e'][sole_edge]-ev['H_a'][sole_edge]
    tx=np.abs(ev['gamma']-k.BASE_ANGLES).max(axis=0)
    drive=np.abs(np.gradient(ev['gamma'],ev['t'],axis=0)).max(axis=0)
    order=[dict(progress=float(t),height_mm=float(h),E=bool(x[0]),W=bool(x[1]),A=bool(x[2]))
           for t,h,x in zip(ev['t'][transitions],ev['H'][transitions],ev['contacts'][transitions])]
    return dict(rank2_on_active_segments=no_rank_loss,min_sigma_mm_per_rad=float(sv[:,1].min()),
                max_inverse_velocity_rad_per_m=float(1000/sv[:,1].min()),
                min_transmission_deg=float(ev['transmission'].min()),min_projected_gap_mm=float(ev['min_clear'].min()),
                peak_normalized_drive_deg=drive.tolist(),
                transition_absolute_gamma_need_deg=tx.tolist(),
                stand_E_100N_foot_torque_Nm=(.1*j_e[0,1]).tolist(),
                wheel_W_100N_support_torque_Nm=(.1*j_w[-1,1]).tolist(),
                wheel_two_contacts_total_100N_torque_Nm=(.1*(row[17]*j_w[-1,1]+(1-row[17])*j_a[-1,1])).tolist(),
                peak_active_contact_100N_torque_Nm=(.1*np.abs(active_j[:,1]).max(axis=0)).tolist(),
                first_main_contact_t=float(ev['t'][start_wheel]),first_main_contact_H_mm=float(candidate_height[0]),
                caster_clearance_at_main_transfer_mm=float(-offset[0]),
                contact_sequence=order,vertical_caster_offset_mm=[float(offset.min()),float(offset.max())],
                adjusted_caster_min_projected_gap_mm=float(caster_body_clear.min()),
                adjusted_wheel_phase_min_support_margin_mm=float(margin.min()),
                adjusted_wheel_phase_min_drive_share=float(np.min(share)),
                foot_only_max_sagittal_offset_mm=float(abs(foot_x).max()),
                caster_gap_when_foot_offset_reaches_50mm=float(sole_stroke),
                rigid_wheel_phase_single_support_fraction=float(np.mean(wheeled&~ev['contacts'][:,1:].all(axis=1))))


def walk_fine(row):
    x=np.arange(-100,101,dtype=float)
    params=np.broadcast_to(row[:13],(len(x),13))
    pose,ok=k.inverse(params[:,:10],np.column_stack((x,np.full(len(x),-750))))
    check=b.evaluate(params,pose,0)
    gamma=np.stack((k.azimuth(pose[0]),k.azimuth(pose[1])),axis=-1)
    sv=np.linalg.svd(foot_jacobian(*pose[:3],params[:,4]),compute_uv=False)
    return dict(valid=bool(ok.all() and check['wheel_gap'].min()>0 and check['caster_gap'].min()>0 and
                           check['min_clear'].min()>=0 and sv[:,1].min()>0),
                angle_need=np.abs(gamma-k.BASE_ANGLES).max(axis=0).tolist(),
                gamma_range_deg=np.stack((gamma.min(axis=0),gamma.max(axis=0)),axis=1).tolist(),
                min_wheel_gap_mm=float(check['wheel_gap'].min()),min_caster_gap_mm=float(check['caster_gap'].min()),
                min_sigma_mm_per_rad=float(sv[:,1].min()),min_transmission_deg=float(check['transmission'].min()))


def write_route(name,row,ev):
    path=b.OUT/f'{name}_切换轨迹.csv'
    with path.open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['progress','O离地_mm','gamma1_deg','gamma2_deg','机身俯仰_deg','B_J1_CAD_deg','B_J5_CAD_deg',
                         'M3相对现仿真零点_deg','M4相对现仿真零点_deg','脚掌间隙_mm','主轮间隙_mm','辅助轮间隙_mm',
                         '主轮相对O水平_mm','辅助轮相对O水平_mm','最小投影净距_mm','有效传动角_deg'])
        for i,t in enumerate(ev['t']):
            g=ev['gamma'][i]; delta=g-k.BASE_ANGLES
            writer.writerow([f'{x:.7f}' for x in (t,ev['H'][i],*g,ev['pitch'][i],*(k.B_CAD_ZERO+delta[0]),
                             delta[1],delta[1],ev['foot_gap'][i],ev['wheel_gap'][i],ev['caster_gap'][i],
                             ev['world'][-1][i,0],ev['caster'][i,0],ev['min_clear'][i],ev['transmission'][i])])


def main():
    global_rows=np.load(b.OUT/'全局候选.npy')
    first,s1=refine(seeds(global_rows),np.array([30,58,8,8,.08,9,.055,30,8,7,36,13]),11,721)
    merged=np.vstack((global_rows,first))
    second,s2=refine(seeds(merged),np.array([12,26,3,3,.035,4,.025,12,3,3,15,6]),11,773)
    merged=np.vstack((merged,second))
    np.save(b.OUT/'局部与全局候选.npy',merged)
    # Count direct paths for every endpoint+walking row in the global search.
    paths=np.array([b.route(row,161)['valid'] for row in global_rows])
    count_global=[int(np.count_nonzero(paths&(global_rows[:,15]<=w))) for w in k.WIDTHS]
    np.save(b.OUT/'全局直连路径标记.npy',paths)
    choice=[]
    st=k.standing(merged[:,:10]); t=merged[:,4]
    stance_torque=.1*abs(foot_jacobian(*st[:3],t)[:,1,:]).max(axis=1)
    # Portfolio metrics represent different engineering preferences.
    scores={
        'B1_最小行程':merged[:,15]+.005*abs(merged[:,7]-450)-.001*merged[:,16],
        'B2_目标高度与支撑':abs(merged[:,7]-450)*3 + merged[:,15] + 40*abs(merged[:,17]-.70)
                             -.15*merged[:,16]+.025*(merged[:,0]+merged[:,1]),
        'B3_紧凑杆长':merged[:,0]+merged[:,1]+.6*abs(merged[:,7]-450)+1.5*merged[:,15],
        'B4_近水平与主轮基准':abs(merged[:,8])*5+abs(merged[:,5]-125)*.6+abs(merged[:,6]-.35)*45
                               +abs(merged[:,7]-450)*.5+1.2*merged[:,15]-.06*merged[:,16],
        'B5_限角低力矩':stance_torque+.02*merged[:,15]+.3*abs(merged[:,7]-450),
    }
    previous=[]
    for name,score in scores.items():
        eligible=np.ones(len(merged),bool)
        if name.startswith('B2'):
            eligible&=(merged[:,16]>=45)&(merged[:,17]<=.85)
        if name.startswith('B3'):
            eligible&=merged[:,16]>=30
        if name.startswith('B4'):
            eligible&=(merged[:,15]<=40)&(merged[:,16]>=30)&(merged[:,18]>=25)
        if name.startswith('B5'):
            eligible&=(merged[:,15]<=20)&(merged[:,16]>=35)&(merged[:,19]>=5)
        for index in np.argsort(np.where(eligible,score,np.inf)):
            if not eligible[index]: break
            row=merged[index]
            if any(norm(row[:2]-x[:2])<20 and abs(row[4]-x[4])<.06 for x in previous):
                continue
            ev=b.route(row,1201)
            if not ev['valid']:
                continue
            fit=walk_fine(row)
            if not fit['valid']:
                continue
            metrics=route_metrics(row,ev)
            if not metrics['rank2_on_active_segments']:
                continue
            previous.append(row)
            need=max(*fit['angle_need'],*metrics['transition_absolute_gamma_need_deg'])
            ce,pd,*_=k.constants(row[:10])
            gamma_ranges=np.array(fit['gamma_range_deg'])
            gamma_ranges[:,0]=np.minimum(gamma_ranges[:,0],ev['gamma'].min(axis=0))
            gamma_ranges[:,1]=np.maximum(gamma_ranges[:,1],ev['gamma'].max(axis=0))
            summary=dict(name=name,parameters=row.tolist(),lengths_mm=[row[0],row[1],row[4]*ce,pd,(1-row[4])*ce],
                         true_angle_window_need_deg=need,walk=fit,
                         gamma_absolute_range_deg=gamma_ranges.tolist(),**metrics)
            choice.append(summary); write_route(name,row,ev)
            print(name,'height',row[7],'angle',need,'clearance',metrics['min_projected_gap_mm'],
                  'stance',row[2:4],'roll',row[13:15],'stroke',metrics['vertical_caster_offset_mm'],flush=True)
            break
    payload=dict(local=[s1,s2],global_direct_path_counts=count_global,candidates=choice)
    (b.OUT/'方案B_候选与细化统计.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')


if __name__=='__main__':
    main()
