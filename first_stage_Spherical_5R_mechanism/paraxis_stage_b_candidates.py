"""Ablate one historical proxy for archived inputs, then verify a small shortlist."""

from collections import Counter
from dataclasses import replace
from functools import lru_cache

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from scipy.stats import qmc, spearmanr

import paraxis_audit_history as archive
import paraxis_contact_model as m
import paraxis_contact_paths as r3
import paraxis_round4_lateral as lateral
import paraxis_round4_support as support
import paraxis_round5_loads as old
import paraxis_stage_b_geometry as g
from paraxis_stage_b_interface import table, write
import search_footwheel as k
import search_footwheel_b as b


PROXY=archive.NAMES.index('mainwheel_DP')
FLOOR=archive.NAMES.index('rod_ground')
GEOMETRY_PRECISION=8


def row_from_record(a):
    keys=('OC_mm','OD_mm','stand_phi1_deg','stand_phi2_deg','cp_ce','R_mm','cw_ce','wheel_O_mm',
          'tilt_deg','body_pitch_deg','caster_long_mm','caster_R_mm','caster_normal_mm','end_phi1_deg',
          'end_phi2_deg','window_deg')
    return np.r_[[float(a[k1]) for k1 in keys],np.zeros(6)]


def archived():
    sources={}
    from paraxis_audit_cad import read
    raw=read(archive.OUT/'第一轮±40历史分支端点约束逐行.csv')
    cols=archive.NAMES+archive.NONPROJ
    sources['R1']=[row_from_record(x) for x in raw if x['mainwheel_DP']=='True' and
                   sum(x[n]=='True' for n in cols)==1]
    # Replay only the two archived N0372 local batches, with the old seed and order;
    # Phase A stored the full size and independent failure counts.
    design=r3.read_designs()['N0372']
    bounds=archive.r2.BOUNDS.copy()
    bounds[5]=[82.5,125.]
    directions=(2*qmc.Sobol(12,scramble=True,seed=649).random_base2(14)-1.)*np.array(
               [42,35,8,9,.07,35,.08,0,7,7,34,12])
    local=np.clip(design.row[:12]+directions,bounds[:,0],bounds[:,1])
    local[:,7]=450.
    for name,radius in (('R3_165_250',None),('R3_200',100.)):
        current=local.copy()
        if radius is not None:
            current[:,5]=radius
        data=[]
        for direction in (1,-1):
            for arr,_ in b.endpoints(current,direction):
                q=arr[:,:13]
                s=k.standing(q[:,:10])
                f,regular=k.forward(q[:,:10],arr[:,13:15])
                a=b.evaluate(q,s,0.)
                t=b.evaluate(q,f,q[:,9])
                margins=np.minimum(archive.clearance(q,s,0.,a),archive.clearance(q,f,q[:,9],t))
                keep=((arr[:,15]<=40.)&regular&(margins[:,PROXY]<0.)&
                      (np.delete(margins,PROXY,axis=1)>=0.).all(axis=1)&(a['wheel_gap']>0.)&
                      (a['caster_gap']>0.)&(a['transmission']>1.)&(t['foot_gap']>=20.-1.e-8)&
                      (t['transmission']>1.))
                data.extend(arr[keep])
        sources[name]=data
    assert [len(v) for v in sources.values()]==[1358,2065,1877]
    return sources


def keys(row):
    # Mechanism includes opening/assembly phase, not just six derived lengths.
    # Hardware geometry adds both wheels and bracket. Branch data adds final pose.
    mechanism=tuple(np.round(row[:5],GEOMETRY_PRECISION))
    hardware=mechanism+tuple(np.round(row[[5,6,10,11,12]],GEOMETRY_PRECISION))
    branch=hardware+tuple(np.round(row[[7,8,9,13,14]],GEOMETRY_PRECISION))
    return mechanism,hardware,branch


def merge(sources):
    unique={}
    summary={}
    for name,rows in sources.items():
        seen=[set() for _ in range(3)]
        for row in rows:
            ids=keys(row)
            for q,x in zip(seen,ids):
                q.add(x)
            unique.setdefault(ids[-1],dict(row=row,source=[]))['source'].append(name)
        summary[name]=dict(raw=len(rows),mechanism_parameters=len(seen[0]),
                          with_wheel_mounts=len(seen[1]),distinct_endpoint_branches=len(seen[2]))
    summary['all']=dict(raw=sum(len(v) for v in sources.values()),mechanism_parameters=len({keys(v['row'])[0] for v in unique.values()}),
                        with_wheel_mounts=len({keys(v['row'])[1] for v in unique.values()}),distinct_endpoint_branches=len(unique))
    return list(unique.values()),summary


def masses(row,pose,pitch,total):
    c,d,p,e=pose
    ce,pd,*_=k.constants(row[:10])
    w=c+row[6]*(e-c)
    a=b.caster_point(row,pose)
    body=total-6.24-2*(.52*row[0]/1000+.52*row[1]/1000+.40*ce/1000+.48*pd/1000+1.41)
    weights=np.array([.52*row[0]/1000,.52*row[1]/1000,.40*ce/1000,.48*pd/1000,.18,1.,.23])
    pc=k.rotate(np.array([c/2,d/2,(c+e)/2,(d+p)/2,e,w,a]),pitch)
    pc[4]+=np.array([-.025,-.025])*1000
    com=(2*weights@pc+body*k.rotate(np.array([0.,75.]),pitch))/total
    return com,weights,w,a


def angle_need(phase):
    return k.arm_margin(phase)


def screening(row):
    ce,pd,*_=k.constants(row[:10])
    params=row[:13]
    q=np.tile(params,(21,1))
    ps=k.standing(params[:10])
    pe,regular=k.forward(params[:10],row[13:15])
    cs=b.evaluate(params,ps,0.)
    en=b.evaluate(params,pe,row[9])
    legacy=np.minimum(archive.clearance(params,ps,0.,cs),archive.clearance(params,pe,row[9],en))
    xy=np.column_stack((np.linspace(-100,100,21),np.full(21,-750.)))
    path,well=k.inverse(q[:,:10],xy)
    ev=b.evaluate(q,path,0.)
    cl=archive.clearance(q,path,0.,ev)
    ground_corrected={}
    for name,res in [('stand',cs),('wheel',en),('gait',ev)]:
        minimum=np.minimum.reduce([res['world'][j][...,1] for j in (0,1,2)])
        ground_corrected[name]=np.min(minimum+res['H']-7.)
    both=np.r_[legacy[None,:],cl]
    other=np.delete(both,PROXY,axis=1).min()
    gait=angle_need(np.stack([k.azimuth(path[0]),k.azimuth(path[1])],axis=-1))
    contact=max(abs(float(en['H']-row[7])),abs(float(en['wheel_gap'])),abs(float(en['caster_gap'])))
    basic=bool(regular and np.delete(legacy,PROXY).min()>=-1.e-7 and contact<1.e-6 and
               en['foot_gap']>=20.-1.e-8 and cs['wheel_gap']>0 and cs['caster_gap']>0 and
               min(cs['transmission'],en['transmission'])>1.)
    flags=dict(circle_not_closed=not well.all(),outer_proxy_conflict=other<0.,
               wheel_in_ground_during_gait=bool(np.min(ev['wheel_gap'])<=0 or np.min(ev['caster_gap'])<=0),
               transmission_too_low=bool(np.min(ev['transmission'])<=1),
               gait_angle_outside_math=bool(gait.max()>40.+1.e-8))
    jac=archive.r2.foot_jacobian(*ps[:3],params[4])
    unit=.1*np.max(abs(jac[1]))
    design=m.Design('history',row)
    static={}
    for name,fixed in [('15kg',True),('fixed_components',False)]:
        total=g.mass_scenario(design,fixed).mass
        com,_,_,_=masses(params,ps,0.,total)
        cop=.09*1000-abs(com[0])
        cg,weights,w,a=masses(params,pe,row[9],total)
        wp=k.rotate(w,row[9]); ap=k.rotate(a,row[9])
        support_margin=min(cg[0]-min(wp[0],ap[0]),max(wp[0],ap[0])-cg[0])
        share=(cg[0]-ap[0])/(wp[0]-ap[0])
        static[name]=(total,cop,support_margin,share)
    return dict(OC_mm=row[0],OD_mm=row[1],CP_mm=ce*row[4],PE_mm=ce*(1-row[4]),CE_mm=ce,DP_mm=pd,
         cp_ce=row[4],wheel_diameter_mm=2.*row[5],wheel_ratio=row[6],wheel_height_mm=row[7],body_pitch_deg=row[9],
         stand_phi1_deg=row[2],stand_phi2_deg=row[3],final_phi1_deg=row[13],final_phi2_deg=row[14],
         endpoint_geometry=basic,gait_pass=basic and not any(flags.values()),**flags,
         stand_100N_phi_peak_Nm=unit,remaining_proxy_min_mm=other,
         wheel_DP_min_mark_mm=both[:,PROXY].min(),endpoint_wheel_DP_min_mark_mm=legacy[PROXY],
         legacy_ground_min_mm=both[:,FLOOR].min(),corrected_ground_min_mm=min(ground_corrected.values()),
         corrected_endpoint_ground_min_mm=min(ground_corrected['stand'],ground_corrected['wheel']),
         need_gait_deg=max(row[15],gait.max()),endpoint_contact_error_mm=contact,
         **{f'{name}_{key}':v for name,res in static.items() for key,v in
            zip(('mass','stand_CoP_mm','wheel_margin_mm','wheel_drive_share'),res)})


def candidate_opt(d,fixed,starts):
    sc=g.mass_scenario(d,fixed)
    @lru_cache(maxsize=8)
    def point(xx):
        x=np.array(xx)
        geo=g.geometry(d,x,sc,mark_only=True)
        if not geo['reg'][0]:
            return geo,None,None
        st=g.state(d,geo,sc)
        torque,moment=g.single_torque(st,sc.mass)
        return geo,st,np.r_[torque,moment]
    def constraints(v):
        geo,st,result=point(tuple(v[:7]))
        if st is None:
            return np.full(15,-1.)
        local=st['cg'][:2]-st['feet'][1,:2]
        return np.r_[geo['error'][0,:-1],.085-abs(local[0]),.045-abs(local[1]),v[-1]-abs(result[:8])]
    choices=[]
    for x in starts:
        initial=point(tuple(x))[-1]
        seed=np.r_[x,max(abs(initial[:8]))+1.e-6 if initial is not None else 30.]
        v=minimize(lambda v:v[-1],np.r_[x,30.],bounds=[*lateral.LIMITS,(0.,140.)],constraints={'type':'ineq','fun':constraints},
                   method='SLSQP', options=dict(maxiter=85,ftol=1.e-8,eps=2.e-6)).x
        for y in (seed,v):
            geo,st,r=point(tuple(y[:7]))
            if st is not None and constraints(y).min()>=-2.e-7:
                choices.append((max(abs(r[:8])),y[:7],geo,st,r))
    if not choices:
        return dict(status='no_endpoint_found',mass_kg=sc.mass,local_seeds=len(starts))
    peak,x,geo,st,r=min(choices,key=lambda q:q[0])
    independent=support.support(st,sc,level='B',normal=(0.,None),mu=.50,edge=.005,want=None)
    assert independent is not None and abs(abs(independent['torque']).max()-peak)<1.e-5
    neutral=g.geometry(d,old.poses()[0],sc,mark_only=True)
    euler=Rotation.from_matrix(g.leg_frame(geo)@g.leg_frame(neutral).transpose(0,2,1)).as_euler('XYZ',degrees=True)
    return dict(status='end_ideal',mass_kg=sc.mass,peak_Nm=peak,continuous=bool(peak<=11.16),
                short=bool(peak<=30.47),angles_deg=np.rad2deg(geo['q'][0]),actuator_relative_deg=np.rad2deg(st['phase']),
                CoP_rel_mm=1000*(st['cg'][:2]-st['feet'][1,:2]),external_M_E_Nm=r[8:],ankle_intrinsic_XYZ_deg=euler,
                wheel_DP_projection_mark_mm=1000*geo['wheel_dp_mark_m'][0],x=x)


def common_pose_decomposition(design,x):
    st=[]
    for fixed in (True,False):
        sc=g.mass_scenario(design,fixed)
        physical=g.geometry(design,x,sc,mark_only=True)
        state=g.state(design,physical,sc)
        T,M=g.single_torque(state,sc.mass)
        st.append(dict(mass_kg=sc.mass,peak_Nm=max(abs(T)),external_wrench_at_E_Nm=M,
                       cop_rel_mm=1000*(state['cg'][:2]-state['feet'][1,:2])))
    return dict(fixed_total_15kg=st[0],fixed_chassis_and_component_budget=st[1])


def direct_path(d):
    row=d.row
    t=np.linspace(0.,1.,161)
    w=t*t*(3.-2.*t)
    q=row[2:4]+w[:,None]*(row[13:15]-row[2:4])
    z=np.tile(row[:13],(len(t),1))
    p,closed=k.forward(z[:,:10],q)
    ev=b.evaluate(z,p,w*row[9])
    clear=archive.clearance(z,p,w*row[9],ev)
    ground=np.minimum.reduce([ev['world'][i][:,1] for i in (0,1,2)])+ev['H']-7.
    # This is the historical synchronous shape path. Foot drift is checked in
    # world-relative support intervals; it has no actively planned contact transfer.
    all_other=np.delete(clear,PROXY,axis=1).min(axis=1)
    retained=closed&(all_other>=-1.e-7)&(ev['transmission']>1.)&(ground>=-1.e-7)&(angle_need(q)<=40.+1.e-7)
    com=np.array([masses(row,tuple(x[i] for x in p),w[i]*row[9],15.)[0][0] for i in range(len(t))])
    support_margin=[]
    load_balance=[]
    peak=[]
    ankle=replace(d,ankle_limit=5.)
    for i in range(len(t)):
        r=m.contact_model(ankle,m.orientations(np.deg2rad(np.tile(q[i],(2,1)))),np.deg2rad(w[i]*row[9]),0.,15.)
        success=r is not None and r['success']
        support_margin.append(float(r['margin']*1000) if r is not None else None)
        load_balance.append(bool(success))
        peak.append(float(max(abs(r['torque']))) if success else None)
    series=[dict(frame=i,phase_s=t[i],height_mm=ev['H'][i],E_gap_mm=ev['foot_gap'][i],
          wheel_gap_mm=ev['wheel_gap'][i],caster_gap_mm=ev['caster_gap'][i],marked_W_DP_mm=clear[i,PROXY],
          ground_mm=ground[i],other_proxy_mm=all_other[i],com_x_mm=com[i],support_margin_mm=support_margin[i],
          force_balance_optimistic_5Nm=load_balance[i],torque_peak_Nm=peak[i]) for i in range(len(t))]
    return dict(total_frames=len(t),geometry_samples_pass=int(retained.sum()),
           contact_force_samples_pass=sum(load_balance),continuous_torque_sample_pass=sum(x is not None and x<=11.16 for x in peak),
           first_failing_load_frame=next((i for i,x in enumerate(load_balance) if not x),None),
           full_quasistatic=bool(retained.all() and all(load_balance))),series


def main():
    items,summary=merge(archived())
    for i,item in enumerate(items):
        item['id']=f'H{i+1:04d}'
        item['info']=screening(item['row'])
    base=dict(id='N0372',row=g.BASE.row,source=['baseline'],info=screening(g.BASE.row))
    table('B2_历史候选分级总表.csv',[dict(id=o['id'],source='|'.join(sorted(set(o['source']))),**o['info']) for o in items])
    pool=[]
    for item in items:
        q=item['info']
        mass_pass=all(q[f'{mode}_stand_CoP_mm']>=5 and q[f'{mode}_wheel_margin_mm']>=5
                      and q[f'{mode}_wheel_drive_share']>=.55 for mode in ('15kg','fixed_components'))
        if q['gait_pass'] and mass_pass:
            pool.append(item)
    summary['waterfall']=dict(endpoint_geometry=sum(v['info']['endpoint_geometry'] for v in items),
       gait_pass=sum(v['info']['gait_pass'] for v in items),basic_both_mass_pass=len(pool),
       ground_proxy_false_positive_only_standalone=sum(v['info']['legacy_ground_min_mm']<0<=v['info']['corrected_ground_min_mm'] for v in items))
    summary['historical_ground_reaudit_including_rejected']=ground_counter()
    def sample_key(item): return item['id']
    select=[]
    if pool:
        local=[a for a in pool if any(s.startswith('R3') for s in a['source'])]
        global_only=[a for a in pool if 'R1' in a['source']]
        for name,part,order in (
            ('local minimum 100N gain',local,lambda v:v['stand_100N_phi_peak_Nm']),
            ('local fixed 200', [a for a in local if 'R3_200' in a['source']],lambda v:v['stand_100N_phi_peak_Nm']),
            ('local closest baseline',local,lambda v:abs(v['CE_mm']-536.19)+abs(v['OC_mm']-403.84)+abs(v['OD_mm']-150)),
            ('local shortest CE',local,lambda v:v['CE_mm']),
            ('wide minimum standing gain',global_only,lambda v:v['stand_100N_phi_peak_Nm'])):
            part=[o for o in part if keys(o['row'])[0] not in {keys(v['row'])[0] for v in select}]
            if part:
                chosen=min(part,key=lambda x:(order(x['info']),sample_key(x)))
                chosen['selection']=name
                select.append(chosen)
    _,a,beta=old.poses()
    starts=[a,beta,np.array([.04,.21,-.24,0.,0.,0.,0.])]
    comparisons=[]
    for item in [base,*select]:
        d=m.Design(item['id'],item['row'])
        res={label:candidate_opt(d,fixed,starts) for label,fixed in [('15kg',True),('fixed_components',False)]}
        # Reuse a converged posture across mass models so a small mass change
        # is not confused with the optimizer finding a different branch.
        for name,other,fixed in (('15kg','fixed_components',True),('fixed_components','15kg',False)):
            if res[other]['status']=='end_ideal':
                test=candidate_opt(d,fixed,[res[other]['x']])
                if test['status']=='end_ideal' and test['peak_Nm']<res[name].get('peak_Nm',np.inf):
                    res[name]=test
        nominal=next((r['x'] for r in res.values() if r['status']=='end_ideal'),None)
        comparisons.append(dict(id=item['id'],source=item['source'],selection=item.get('selection','N0372 control'),
                                row=item['row'],screening=item['info'],results_3D=res,
                                same_pose_mass_decomposition=common_pose_decomposition(d,nominal) if nominal is not None else None))
        print(item['id'],[(z,r.get('peak_Nm')) for z,r in res.items()],flush=True)
    calculate=[z for z in comparisons if z['results_3D']['15kg']['status']=='end_ideal']
    for a in comparisons:
        obj=lambda s:np.array([s['results_3D']['15kg']['peak_Nm'],s['results_3D']['fixed_components'].get('peak_Nm',1.e4),
                       s['row'][0]+s['row'][1],s['screening']['need_gait_deg'],-s['screening']['15kg_wheel_margin_mm']])
        a['pareto_in_evaluated_3D_subset']=a in calculate and not any(
            np.all(obj(b)<=obj(a)+1.e-8) and np.any(obj(b)<obj(a)-1.e-8) for b in calculate if b is not a)
    small=sorted([z for z in calculate if z['id']!='N0372'],
                 key=lambda z:z['results_3D']['15kg']['peak_Nm'])[:2]
    for a in [comparisons[0],*small]:
        score,series=direct_path(m.Design(a['id'],a['row']))
        a['legacy_representative_continuous_path']=score
        table(f'B2_{a["id"]}_161点路径核验.csv',series)
    corr={}
    idx=('cp_ce','CE_mm','OC_mm','OD_mm','DP_mm')
    for key in idx:
        same=[x['info'] for x in pool]
        if len(same)>1 and len({s[key] for s in same})>1:
            corr[key]=float(spearmanr([s[key] for s in same],[s['stand_100N_phi_peak_Nm'] for s in same]).statistic)
    summary['spearman_paired_to_standing_100N_phi_torque_geometric_proxy CoP_unconstrained']=corr
    summary['failure_masks']=dict(Counter('|'.join(x for x in ('circle_not_closed','outer_proxy_conflict',
              'wheel_in_ground_during_gait','transmission_too_low','gait_angle_outside_math') if i['info'][x]) or 'pass' for i in items))
    write('B2_约束消融与候选评估.json',dict(counts=summary,compared=comparisons))


def ground_counter():
    """Audit all archived ±40 R1 endpoint rows that tripped the old H term."""
    from paraxis_audit_cad import read
    rows=read(archive.OUT/'第一轮±40历史分支端点约束逐行.csv')
    values=[]
    for row in rows:
        if row['rod_ground']!='True':
            continue
        f=screening(row_from_record(row))
        values.append(f)
    return dict(triggered_at_endpoint=len(values),
                endpoint_floor_no_penetration=sum(a['corrected_endpoint_ground_min_mm']>=0 for a in values),
                endpoint_floor_penetration_even_with_aux_height=sum(a['corrected_endpoint_ground_min_mm']<0 for a in values),
                gait_and_endpoint_floor_no_penetration=sum(a['corrected_ground_min_mm']>=0 for a in values),
                penetrates_even_using_H_with_aux=sum(a['corrected_ground_min_mm']<0 for a in values))


if __name__=='__main__':
    main()
