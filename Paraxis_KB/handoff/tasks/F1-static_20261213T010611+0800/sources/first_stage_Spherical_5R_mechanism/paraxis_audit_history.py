"""Stage A. Replay historical point sets without writing to any historical output."""

import csv
import json
from collections import Counter

import numpy as np
from scipy.stats import qmc

import optimize_footwheel_b2 as r2
import paraxis_contact_paths as r3
import refine_footwheel_b as rf
import search_footwheel as k
import search_footwheel_b as b

OUT=b.OUT/'第五轮_阶段A数学复审'
NAMES=(
    'motor_CPE','motor_DP','motor_mainwheel','mainwheel_foot_disk',
    'mainwheel_OC','mainwheel_OD','OC_DP','OD_CPE','DP_foot_disk','rod_ground',
    'mainwheel_DP','motor_caster','caster_foot_disk','caster_mainwheel',
    'caster_DP','caster_OD','caster_stay_OD','caster_stay_DP',
)
NONPROJ=('stand_main_wheel_lift','stand_caster_lift','stand_transmission',
         'wheel_foot_lift_20','wheel_transmission')


def emit(name,data):
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,default=lambda x:x.tolist()),'utf-8')


def report_csv(name, data):
    if data:
        with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)


def clearance(q,pose,pitch,ev):
    c,d,p,e=pose
    oc,od,r,s,ra=(q[...,i] for i in (0,1,5,6,11))
    w=c+s[...,None]*(e-c)
    a=b.caster_point(q,pose)
    ca,da=c*(k.ARM_START/oc)[...,None],d*(k.ARM_START/od)[...,None]
    cr=k.LINK_RADIUS
    n=k.norm
    sr=k.segment_radius
    wc,wd,wp,_we,_ww=ev['world']
    no_caster_floor=ev['H']-np.maximum(0.,ev['H_a']-np.maximum(ev['H_w'],ev['H_e']))
    cols=(sr(c,e)-k.MOTOR_RADIUS-cr,sr(d,p)-k.MOTOR_RADIUS-cr,n(w)-k.MOTOR_RADIUS-r,
          n(e-w)-r-k.FOOT_RADIUS,sr(ca-w,c-w)-r-cr,sr(da-w,d-w)-r-cr,
          k.seg_distance(ca,c,d,p)-2*cr,k.seg_distance(da,d,c,e)-2*cr,
          sr(d-e,p-e)-k.FOOT_RADIUS-cr,np.minimum.reduce((wc[...,1],wd[...,1],wp[...,1]))+no_caster_floor-cr,
          sr(d-w,p-w)-r-cr,n(a)-k.MOTOR_RADIUS-ra,n(a-e)-ra-k.FOOT_RADIUS,n(a-w)-ra-r,
          sr(d-a,p-a)-ra-cr,sr(da-a,d-a)-ra-cr,k.seg_distance(c,a,da,d)-2*cr,k.seg_distance(c,a,d,p)-2*cr)
    res=np.stack(cols,axis=-1)
    assert np.max(abs(res.min(axis=-1)-ev['min_clear']),initial=0.)<1.e-8
    return res


def masks_summary(values,names):
    result={}
    num=values.sum(axis=1)
    for i,name in enumerate(names):
        m=values[:,i]
        result[name]=dict(any=int(m.sum()),exclusive=int((m&(num==1)).sum()))
    return result,Counter({''.join(('1' if v else '0') for v in row):n for row,n in
                           zip(*np.unique(values,axis=0,return_counts=True))})


def walk_split(q):
    least=np.full((len(q),len(NAMES)),np.inf)
    flags=np.zeros((len(q),4),dtype=bool)
    angle=np.zeros(len(q))
    for distance in np.linspace(-100,100,21):
        pose,regular=k.inverse(q[:,:10],np.broadcast_to([distance,-750],(len(q),2)))
        ev=b.evaluate(q,pose,0)
        least=np.minimum(least,clearance(q,pose,0,ev))
        flags |= np.column_stack((~regular,ev['wheel_gap']<=0,ev['caster_gap']<=0,ev['transmission']<=1))
        angle=np.maximum(angle,k.arm_margin(np.stack((k.azimuth(pose[0]),k.azimuth(pose[1])),axis=-1)))
    return least,flags,angle


def replay(label,designs,expected):
    blocks=[]
    endpoint_mask=[]
    envelope=[]
    wind=[]
    saved=[]
    survivors=[]
    for i in range(0,len(designs),32768):
        for direction in (1,-1):
            for rows,ok in b.endpoints(designs[i:i+32768],direction):
                q=rows[:,:13]
                st=k.standing(q[:,:10])
                pf,reg=k.forward(q[:,:10],rows[:,13:15])
                assert reg.all()
                ef=b.evaluate(q,st,0)
                et=b.evaluate(q,pf,q[:,9])
                cz=np.minimum(clearance(q,st,0,ef),clearance(q,pf,q[:,9],et))
                other=np.column_stack((ef['wheel_gap']<=0,ef['caster_gap']<=0,ef['transmission']<=1,
                                       et['foot_gap']<20-1e-8,et['transmission']<=1))
                check=(cz>=0).all(axis=1)&~other.any(axis=1)
                # The independent forward calculation only differs by floating point noise.
                if not np.array_equal(ok,check):
                    dev=ok!=check
                    assert np.max(abs(cz.min(axis=1)[dev]),initial=0.)<1.e-7
                blocks.append(rows)
                endpoint_mask.append(np.column_stack((cz<0,other)))
                envelope.append(ok)
                g=rows[ok].copy()
                if len(g):
                    wc,wf,wd=walk_split(g[:,:13])
                    walk_ok,walk_need,walk_gap=b.walking(g[:,:13])
                    assert np.array_equal(walk_ok,(wc>=0).all(axis=1)&~wf.any(axis=1))
                    assert np.max(abs(walk_need-wd),initial=0.)<1.e-7
                    g[:,15]=np.maximum(g[:,15],walk_need)
                    g[:,19]=np.minimum(g[:,19],walk_gap)
                    wind.append(g[:,15])
                    saved.append(np.column_stack((wc<0,wf)))
                    survivors.append(g[walk_ok&(g[:,15]<=60)])
    blocks=np.vstack(blocks); endpoint_mask=np.vstack(endpoint_mask); envelope=np.concatenate(envelope)
    wind=np.concatenate(wind)
    walk_mask=np.vstack(saved)
    result=np.vstack(survivors)
    counts=[]
    report={}
    for width in k.WIDTHS:
        take=blocks[:,15]<=width
        poses=endpoint_mask[take]
        other=poses[:,len(NAMES):].any(axis=1)
        projected=poses[:,:len(NAMES)].any(axis=1)
        all_names=NAMES+NONPROJ
        by_field,patterns=masks_summary(poses,all_names)
        with_wind=blocks[envelope,15]<=width
        wm=np.column_stack((walk_mask[with_wind,:],wind[with_wind]>width))
        walk_names=NAMES+('walk_branch','walk_main_ground','walk_caster_ground','walk_transmission','walk_angle')
        by_walk,wp=masks_summary(wm,walk_names)
        numbers=[int(take.sum()),int((take&envelope).sum()),int((result[:,15]<=width).sum())]
        counts.append(numbers)
        report[str(width)]=dict(counts=numbers,only_projection_fail=int((projected&~other).sum()),
              only_nonprojection_fail=int((other&~projected).sum()),both_fail=int((other&projected).sum()),
              endpoint_reasons=by_field,endpoint_combinations=patterns,endpoint_mask_order=all_names,
              walking_mask_order=walk_names,walking_reasons=by_walk,walking_combinations=wp,
              masked_counts_difference=int((~poses.any(axis=1)).sum())-numbers[1])
    if expected is not None:
        assert counts==expected,(label,counts,expected)
    book=dict(name=label,samples=len(designs),counts=counts,width_breakdown=report)
    emit(f'复放_{label}.json',book)
    if label=='B1_全局':
        take=blocks[:,15]<=40
        detail=[]
        for q,mask,passed in zip(blocks[take],endpoint_mask[take],envelope[take]):
            row=dict(OC_mm=q[0],OD_mm=q[1],stand_phi1_deg=q[2],stand_phi2_deg=q[3],cp_ce=q[4],
                     R_mm=q[5],cw_ce=q[6],wheel_O_mm=q[7],tilt_deg=q[8],body_pitch_deg=q[9],
                     caster_long_mm=q[10],caster_R_mm=q[11],caster_normal_mm=q[12],
                     end_phi1_deg=q[13],end_phi2_deg=q[14],window_deg=q[15],clearance_mm=q[19],passed=bool(passed))
            row.update({name:bool(x) for name,x in zip(NAMES+NONPROJ,mask)})
            detail.append(row)
        report_csv('第一轮±40历史分支端点约束逐行.csv',detail)
        saved_results=[]
        all_b=blocks[take]
        failed=endpoint_mask[take]
        q=all_b[:,:13]
        st=k.standing(q[:,:10])
        ce,pd,*_=k.constants(q[:,:10])
        static_unit_peak=.1*abs(r2.foot_jacobian(*st[:3],q[:,4])[:,1,:]).max(axis=1)
        source_mask=failed[:,NAMES.index('mainwheel_DP')] & (failed.sum(axis=1)==1)
        for cls,mask in [('passed_endpoint',envelope[take]),('rejected_only_mainwheel_DP',source_mask)]:
            for which,value in [('total_OC_OD_mm',q[:,0]+q[:,1]),('stand_phi_peak_per100N_Nm',static_unit_peak),
                                ('CE_mm',ce),('PD_mm',pd)]:
                saved_results.append(dict(cohort=cls,criterion=which,samples=int(mask.sum()),
                    min=float(np.min(value[mask])),median=float(np.median(value[mask])),
                    p10=float(np.percentile(value[mask],10)),max=float(np.max(value[mask]))))
        report_csv('第一轮_两端存活与仅排主轮DP候选物理量对照.csv',saved_results)
    print(label,counts,flush=True)
    return result


def sampled(bounds,power,seed):
    return qmc.scale(qmc.Sobol(len(bounds),scramble=True,seed=seed).random_base2(power),bounds[:,0],bounds[:,1])


def main():
    original=json.loads((b.OUT/'全局搜索统计.json').read_text('utf-8'))
    expected=json.loads((b.OUT/'方案B_候选与细化统计.json').read_text('utf-8'))
    base=replay('B1_全局',sampled(b.BOUNDS,20,519),original['counts'])
    original_rows=np.load(b.OUT/'全局候选.npy')
    np.testing.assert_allclose(base,original_rows,atol=1.e-9,rtol=0.)
    local_rng=((11,721,[30,58,8,8,.08,9,.055,30,8,7,36,13]),
               (11,773,[12,26,3,3,.035,4,.025,12,3,3,15,6]))
    for i,(power,seed,span) in enumerate(local_rng):
        centers=rf.seeds(base)
        noise=(qmc.Sobol(12,scramble=True,seed=seed).random_base2(power)*2.-1.)*span
        parts=[]
        for j,center in enumerate(centers):
            local=np.clip(center[:12]+noise,b.BOUNDS[:,0],b.BOUNDS[:,1])
            if j%4==0:
                local[:,7]=450.
            parts.append(local)
        rr=replay(f'B1_细化{i+1}',np.concatenate(parts),expected['local'][i]['counts'])
        base=np.vstack((base,rr))
    np.testing.assert_allclose(base,np.load(b.OUT/'局部与全局候选.npy'),atol=1.e-8,rtol=0.)
    s2=json.loads((r2.OUT/'扩展搜索原始统计.json').read_text('utf-8'))
    wide,small,local=s2['studies']
    whole=replay('B2_全轮径',sampled(np.array(wide['bounds']),19,181),wide['counts'])
    pocket=replay('B2_小轮加密',sampled(np.array(small['bounds']),18,193),small['counts'])
    centers=r2.candidate_seeds(np.vstack((whole,pocket)))
    indices=np.random.default_rng(207).choice(len(centers),min(len(centers),75),replace=False)
    use=np.vstack((list(r2.sources().values()),centers[indices]))
    span=np.array(local['half_widths'])
    noise=(qmc.Sobol(12,scramble=True,seed=211).random_base2(10)*2.-1.)*span
    sample=np.concatenate([np.clip(x[:12]+noise,r2.BOUNDS[:,0],r2.BOUNDS[:,1]) for x in use])
    sample[::2,7]=450.
    replay('B2_局部',sample,local['counts'])
    s3=json.loads((r3.m.OUT/'第三轮_轮径局部复筛.json').read_text('utf-8'))['searches']
    designs=r3.read_designs()
    bounds=r2.BOUNDS.copy()
    bounds[5]=[82.5,125.]
    noise=(qmc.Sobol(12,scramble=True,seed=649).random_base2(14)*2.-1.)*np.array([42,35,8,9,.07,35,.08,0,7,7,34,12])
    for study in s3:
        seed=study['seed']; diameter=study['diameter']
        rows=np.clip(designs[seed].row[:12]+noise,bounds[:,0],bounds[:,1])
        rows[:,7]=450.
        if diameter=='200':
            rows[:,5]=100.
        replay(f'B3_{seed}_{diameter}',rows,study['counts'])


if __name__=='__main__':
    main()
