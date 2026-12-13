"""Bounded continuation of the archived horizontal N0372 approach."""

from collections import Counter
from itertools import product

import numpy as np
from scipy.optimize import linprog

import paraxis_round4_joint as joint
import paraxis_stage_b_regression as regression
import paraxis_stage_d_caster as split
import paraxis_stage_d_common as d
import paraxis_staged_foot as foot
import paraxis_staged_paths as paths
from paraxis_stage_e_common import CAP, DESIGN, STAGE_B, read_table, write_json, write_table


MU = .50
EDGE = .003
STOP_STEP = 2.5
HEND = .450
FLOOR = .020
IDEAL = foot.Elastic(1.,0.,0.,0.)
SEGMENTS = ('left_air_to_A','right_W_touch','right_E_unload','roll_to_four_contacts')
SOURCE = STAGE_B/'B4_450_插入定姿加载后联合_有限宽平面逐帧.csv'


def on_wheel(tilt,h,p):
    return paths.pose_wheel(0.,tilt,h,p)


def compose(h,p,L,R,r_x):
    ql=on_wheel(L,h,p)
    if R is None:
        a=paths.at_feet(h,r_x,p,0.)
        qr=a[1] if a is not None else None
    else:
        qr=on_wheel(R,h,p)
    return np.stack((ql,qr)) if ql is not None and qr is not None else None


def payload(h,p,q,mode,normal,tag,u,clear=0.,pin_aux=0.):
    if q is None:
        return None
    st=foot.prepare(DESIGN,q,p)
    if st is None:
        return None
    return dict(config=st,h=h,normal=normal,mode=mode,tag=tag,progress=u,air='horizontal',
                law=IDEAL,z=clear,min_aux=pin_aux)


def matrix(rec,sole,cx,mode='ideal',mu=MU,edge=EDGE):
    st=rec['config']
    if mode=='ideal':
        # The mathematical attitude reference is fixed to world level. The
        # precomputed geometry, mass and Jacobian use the actual body pitch.
        # With the fixed 15 kg budget pitch here affects only the ideal sole.
        st=dict(st,pitch=0.)
        law=IDEAL
        body_sole=True
        air='horizontal'
    else:
        law=mode
        body_sole=False
        air='limit'
    return foot.statics(st,rec['h'],law,sole,cx,rec['mode'],normal=rec['normal'],
                        clearance=rec['z'],air_model=air,mu=mu,edge=edge,motor_limit=CAP,
                        body_sole=body_sole,matrix=True,
                        aux={(0,2):rec['min_aux'],(1,2):rec['min_aux']} if rec['min_aux'] else None)


def check_frame(rec,window,sole,cx):
    if rec is None:
        return 'closure',None
    st=rec['config']
    if np.max(abs(np.rad2deg(st['phi'])))>window+1.e-7:
        return 'window',None
    if paths.s.m.kinematic_clearance(DESIGN,st['q'])<-2.e-6:
        return 'projection',None
    if min(st['xyz'][:,:3,2].ravel()+rec['h'])<.007-2.e-6:
        return 'rod_ground_proxy',None
    m=matrix(rec,sole,cx)
    if m is None:
        return 'contact_geometry',None
    c=np.r_[np.zeros(len(m['bounds'])-1),1.]
    sol=linprog(c,A_eq=m['eq'],b_eq=m['b'],A_ub=m['ub'],b_ub=m['u'],bounds=m['bounds'],method='highs')
    return ('pass',float(sol.fun)) if sol.success else ('force',None)


def prefix():
    raw=read_table(SOURCE)
    output=[]
    for i,x in enumerate(raw):
        h=float(x['height_mm'])/1000
        norm={}
        if i<=113:
            norm[0,1]=float(x['LW_Fz_N'])
        if i==213:
            norm[0,0]=0.
        st=regression.trajectory_pose(DESIGN,np.deg2rad(float(x['pitch_deg'])),x)
        output.append(dict(config=st,h=h,mode=(x['L_mode'],x['R_mode']),normal=norm,
                           progress=float(x['progress']),tag='archived_214',z=0.,min_aux=0.,
                           air='horizontal',law=IDEAL))
    assert len(output)==214
    return output


def branch(start,stage,goal,n,T,landing,finish_clear):
    h0,p0=start['h'],start['config']['pitch']
    l0,r0=start['config']['angle']
    x0=start['config']['xyz'][1,3,0]
    h1,p1,x1=goal
    result=[]
    for i,u in enumerate(np.linspace(0,1,n)):
        h=h0+(h1-h0)*u
        p=p0+(p1-p0)*u
        first,last=i==0,i==n-1
        normal={}
        if stage==0:
            q=compose(h,p,l0+u*(T-l0),None,x0+u*(x1-x0))
            mode=('WA' if last else 'W','E')
            if last:
                normal[0,2]=0.
            z=FLOOR*u*u
        elif stage==1:
            q=compose(h,p,T,landing if last else None,x0+u*(x1-x0))
            mode=('WA','EW' if last else 'E')
            if first: normal[0,2]=0.
            if last: normal[1,1]=0.
            z=FLOOR
        elif stage==2:
            q=compose(h,p,T,landing,0.)
            mode=('WA','EW')
            if first: normal[1,1]=0.
            if last: normal[1,0]=0.
            z=FLOOR
        else:
            q=compose(h,p,T,landing+u*(T-landing),0.)
            mode=('WA','WA' if last else 'W')
            if last: normal[1,2]=0.
            z=finish_clear*u*u
        result.append(payload(h,p,q,mode,normal,SEGMENTS[stage],u,z))
    return result


def grid(stage,start,T,landing,flat):
    h=start['h']
    pitch=[0.] if flat else [0.,-6.,6.,12.,18.]
    if stage==0:
        return [(height,np.deg2rad(p),x) for height,p,x in
                product((.425,.439,.449,.459,.475),pitch,(-.12,-.06788,0.,.080,.16))]
    if stage==1:
        rows=[]
        for height,p in product((.397,.414,.431,.450,.468),pitch):
            st=payload(height,np.deg2rad(p),compose(height,np.deg2rad(p),T,landing,0.),
                       ('WA','EW'),{},'',0.)
            if st:
                rows.append((height,np.deg2rad(p),st['config']['xyz'][1,3,0]))
        return rows
    if stage==2:
        return [(height,np.deg2rad(p),0.) for height,p in product((.411,.425,.438,.450,.466,.481),pitch)]
    return [(HEND,np.deg2rad(p),0.) for p in ([0.] if flat else [0.,6.,12.,19.042201256])]


def chains(window,base,sole,cx,T,landing,flat,floor):
    work=[([],base[-1],0.)]
    search=[]
    branch_failures=[]
    for stage in range(4):
        survivors=[]
        for previous,start,old_cost in work:
            valid=[]
            rejected=Counter()
            for end in grid(stage,start,T,landing,flat):
                locus=branch(start,stage,end,3,T,landing,floor)
                outcome,metric=check_frame(locus[-1],window,sole,cx)
                if outcome!='pass':
                    rejected[outcome]+=1
                    branch_failures.append(dict(window=window,flat=flat,stage=SEGMENTS[stage],stage_type='endpoint',
                                             trial_h_mm=end[0]*1000,trial_pitch_deg=np.rad2deg(end[1]),
                                             trial_right_E_x_mm=end[2]*1000,status=outcome))
                    continue
                _,p,x=end
                cost=.16*metric+abs(end[0]-.450)*6.+abs(p)*1.5
                if stage==0:
                    cost+=abs(x-start['config']['xyz'][1,3,0])*.7
                valid.append((cost,end))
            valid.sort(key=lambda x:x[0])
            for cost,choice in valid[:12]:
                trace=branch(start,stage,choice,17,T,landing,floor)
                status='pass'
                idx=-1
                for i,frame in enumerate(trace):
                    s,_=check_frame(frame,window,sole,cx)
                    if s!='pass':
                        status=s
                        idx=i
                        break
                if status=='pass':
                    survivors.append((previous+[(start,stage,choice)],trace[-1],old_cost+cost))
                else:
                    rejected[status]+=1
                    f=trace[idx]
                    branch_failures.append(dict(window=window,flat=flat,stage=SEGMENTS[stage],stage_type='short_trace',
                               trial_h_mm=choice[0]*1000,trial_pitch_deg=np.rad2deg(choice[1]),
                               trial_right_E_x_mm=choice[2]*1000,status=status,first_failed_sample=idx,
                               first_failed_height_mm=f['h']*1000 if f else None))
            search.append(dict(window=window,flat=flat,stage=SEGMENTS[stage],endpoint_passes=len(valid),
                               endpoint_attempts=len(grid(stage,start,T,landing,flat)),short_path_attempts=min(len(valid),12),
                               failures=dict(rejected)))
        # Keep both low-torque and distinct intermediate geometry.
        survivors.sort(key=lambda r:r[-1])
        former=work
        work=[]
        occupied=set()
        for v in survivors:
            key=tuple(np.round(v[0][-1][2],3))
            if key not in occupied:
                work.append(v)
                occupied.add(key)
            if len(work)==3:
                break
        if not work:
            work=former
            break
    return work,search,branch_failures


def replay_full(base,choices,sole,cx,T,landing,subdiv,floor,window,mu=MU,edge=EDGE,split_check=True):
    seq=list(base)
    for start,stage,end in choices:
        seq.extend(branch(start,stage,end,subdiv,T,landing,floor))
    if choices and len(choices)==4:
        last=seq[-1]
        for j in range(1,17):
            seq.append(dict(last,tag='right_aux_ramp',normal={},min_aux=10. if j==16 else 0.,progress=j/16.))
    matrices=[]
    for i,r in enumerate(seq):
        if r is None:
            return dict(status='dense_closure',failure_step=i),None,seq
        st=r['config']
        if max(abs(np.rad2deg(st['phi']).ravel()))>window+1.e-7:
            return dict(status='dense_window',failure_step=i),None,seq
        if foot.m.kinematic_clearance(DESIGN,st['q'])<-2.e-6 or min(st['xyz'][:,:3,2].ravel()+r['h'])<.007-2.e-6:
            return dict(status='dense_proxy',failure_step=i),None,seq
        m=matrix(r,sole,cx,mu=mu,edge=edge)
        if m is None:
            return dict(status='dense_contact_geometry',failure_step=i),None,seq
        matrices.append(m)
    fit,offsets=joint.couple(matrices,STOP_STEP,STOP_STEP)
    if not fit.success:
        return dict(status='coupled_force',solver_message=fit.message),None,seq
    trace=joint.summarize(matrices,fit.x,offsets,seq,mu,sole,.10)
    for i,(line,ref,rec) in enumerate(zip(trace,matrices,seq)):
        st=rec['config']
        fold=d.chain_angles(st)
        loads=fit.x[offsets[i]:offsets[i+1]]
        M=np.zeros((2,3))
        for j,(leg,typ,xy) in enumerate(ref['contact_blocks']):
            if typ==0:
                pos=np.r_[xy,-rec['h']]-st['xyz'][leg,3]
                M[leg]+=np.cross(pos,loads[3*j:3*j+3])
        for leg in range(2):
            M[leg]+=np.cross(foot.foot_coords(0.,cx),[0,0,-foot.FOOT_MASS*foot.m.G])
        for lg,leg in enumerate('LR'):
            for k,name in enumerate(('ODP','OCP','CPD','EPD')):
                line[f'{leg}_{name}_deg']=fold[lg,k]
            for k,name in enumerate(('roll','pitch','yaw')):
                line[f'{leg}_sole_{name}_hold_Nm']=M[lg,k]
        if 'E' in rec['mode'][1]:
            body_x=seq[0]['config']['xyz'][1,3,0]-st['xyz'][1,3,0]
        elif i>0:
            body_x=trace[i-1]['world_body_x_mm']/1000
        else:
            body_x=0.
        line['world_body_x_mm']=body_x*1000
        for leg in range(2):
            for k,n in enumerate('CDPEWA'):
                v=st['xyz'][leg,k]+[body_x,0.,rec['h']]
                for c,ax in enumerate('xyz'):
                    line[f'{"LR"[leg]}_{n}_{ax}_mm']=1000*v[c]
    peak=max(abs(x[f'M{i}_Nm']) for x in trace for i in range(1,9))
    angles=max(abs(x[f'M{i}_angle_rel_deg']) for x in trace for i in range(1,9))
    forces=np.array([[x[f'{leg}{c}_F{ax}_N'] for leg in 'LR' for c in 'EWA' for ax in 'xyz'] for x in trace])
    result=dict(status='complete_sampled' if len(choices)==4 else 'partial_sampled',peak_Nm=peak,peak_angle_deg=angles,
                minimum_cop_mm=float(min(x['loaded_sole_min_CoP_mm'] for x in trace if x['loaded_sole_min_CoP_mm'] is not None)),
                max_friction_use=float(max(x['friction_use'] for x in trace)),
                max_abs_foot_pitch_hold_Nm=max(abs(x[f'{l}_sole_pitch_hold_Nm']) for x in trace for l in 'LR'),
                minimum_fold_deg={n:min(x[f'{j}_{n}_deg'] for x in trace for j in 'LR') for n in ('ODP','OCP','CPD','EPD')},
                max_sample_force_change_N=abs(np.diff(forces,axis=0)).max(),steps=len(trace),
                last_foot_clearance_mm=[trace[-1][f'{l}_clearance_mm'] for l in 'LR'],
                sample_minimum_support_mm=min(x['geometric_support_margin_mm'] for x in trace),
                last_reactions_N=[trace[-1][f'{l}{f}_Fz_N'] for l in 'LR' for f in 'EWA'])
    if len(choices)==4 and split_check:
        nodes=[(t,r,None) for t,r in split.normal_points(0.)]
        pairs={j:(nodes,None,0) for j in range(2)}
        expanded=[split.add_split(m,r['config'],pairs) for m,r in zip(matrices,seq)]
        separate,which=joint.couple([e[0] for e in expanded],STOP_STEP,STOP_STEP)
        result['split_tread_continuous_math']=bool(separate.success)
        if separate.success:
            for i,(line,(q,data,co)) in enumerate(zip(trace,expanded)):
                other=split.summary(separate.x[which[i]:which[i+1]],q,data,co,line,i)
                line.update({f'split_{k}':v for k,v in other.items() if k not in ('step','stage')})
            result['split_peak_Nm']=max(line['split_peak_Nm'] for line in trace)
            result['split_last_reactions_N']=[trace[-1][f'split_{l}{f}_Fz_N'] for l in 'LR' for f in 'EWA']
        result['passive_C2_recheck_on_same_locus']=None
    return result,trace,seq


def main():
    base=prefix()
    _,sole,cx=paths.config(450)
    old_trace,old_records,_,_=d.baseline()
    T=old_records[-1]['config']['angle'][0]
    landing=np.arcsin((.050-DESIGN.radius)/((1-DESIGN.wheel_ratio)*DESIGN.lengths[2]))
    terminal=payload(HEND,0.,compose(HEND,0.,T,T,0.),('WA','WA'),{},'level_terminal',1.,.039,10.)
    boundary={}
    for w in (40,45,50):
        boundary[w]=dict(status=check_frame(terminal,w,sole,cx)[0],
                         angle_deg=max(abs(np.rad2deg(terminal['config']['phi']).ravel())),
                         foot_mm=1000*(terminal['config']['xyz'][:,3,2]+HEND-.050))
    m=matrix(terminal,sole,cx)
    fit=linprog(np.r_[np.zeros(len(m['bounds'])-1),1.],A_eq=m['eq'],b_eq=m['b'],
                A_ub=m['ub'],b_ub=m['u'],bounds=m['bounds'],method='highs') if m is not None else None
    result_term=dict(windows=boundary,static_torque_Nm=float(fit.fun) if fit and fit.success else None)
    result,search,failed=[],[],[]
    checks=[]
    for window,flat in product((45,50),(True,False)):
        cand,tests,fail=chains(window,base,sole,cx,T,landing,flat,.039)
        search.extend(tests)
        failed.extend(fail)
        good=False
        for j,(choice,terminal_frame,_) in enumerate(cand):
            for n in (41,81):
                rec,trace,seq=replay_full(base,choice,sole,cx,T,landing,n,.039,window)
                rec.update(window=window,flat=flat,trial=j,subdivision=n,
                           segments=[dict(stage=SEGMENTS[st],end_H_mm=end[0]*1000,end_pitch_deg=np.rad2deg(end[1]),
                                           right_E_x_mm=end[2]*1000) for _,st,end in choice])
                if trace:
                    name=f'E2_{window}_{"level" if flat else "pitch"}_{j}_{n}_逐帧.csv'
                    write_table(name,trace)
                    rec['file']=name
                if len(choice)==4 and trace:
                    laws=old_records[793]['law']
                    passive=Counter()
                    passive_frames=[]
                    for i,f in enumerate(seq[213:],213):
                        try:
                            obj=matrix(f,sole,cx,laws)
                        except ValueError:
                            obj=None
                        if obj is None:
                            passive['contact_or_foot_clearance']+=1
                            passive_frames.append(dict(step=i,stage=f['tag'],status='contact_or_foot_clearance'))
                            continue
                        cf=np.r_[np.zeros(len(obj['bounds'])-1),1.]
                        res=linprog(cf,A_eq=obj['eq'],b_eq=obj['b'],A_ub=obj['ub'],b_ub=obj['u'],
                                    bounds=obj['bounds'],method='highs')
                        passive['point_pass' if res.success else 'passive_force_fail']+=1
                        passive_frames.append(dict(step=i,stage=f['tag'],
                            status='point_pass' if res.success else 'passive_force_fail',
                            motor_peak_Nm=float(res.fun) if res.success else None))
                    rec['passive_C2_recheck_on_same_locus']=dict(passive)
                    if window==45 and flat and not checks:
                        write_table('E2_C2脚掌固定路径逐帧对照.csv',passive_frames)
                        for frames,friction,inset in [(81,MU,EDGE),(41,MU,.005),(41,.45,.005)]:
                            other,other_trace,_=replay_full(base,choice,sole,cx,T,landing,frames,.039,45,
                                                          mu=friction,edge=inset,split_check=(frames==81))
                            other.update(points_each_stage=frames,mu=friction,cop_edge_mm=inset*1000)
                            if other_trace:
                                fn=f'E2_加密复核_{frames}_mu{friction:.2f}_CoP{inset*1000:g}mm.csv'
                                write_table(fn,other_trace)
                                other['file']=fn
                            checks.append(other)
                        backwards=[]
                        for step,sample in enumerate(reversed(trace)):
                            sample=dict(sample,source_forward_step=sample['step'],step=step)
                            backwards.append(sample)
                        write_table('E2_水平分支准静态逆序.csv',backwards)
                result.append(rec)
                print(window,flat,j,n,rec['status'],rec.get('peak_Nm'),flush=True)
                if rec['status']=='complete_sampled':
                    good=True
                    break
            if good:
                break
        print('done',window,flat,len(cand),flush=True)
    write_table('E2_未通过姿态与探索记录.csv',failed)
    write_json('E2_水平分支扩窗.json',dict(reference_frames=len(base),historical_terminal_replay=result_term,
             source='B4_450 inserted load ramp, ideal horizontal sole',
             branch_bounds=dict(stage1_h_mm=[425,439,449,459,475],stage2_h_mm=[397,414,431,450,468],
              stage3_h_mm=[411,425,438,450,466,481],pitch_deg=[-6,0,6,12,18],
              HEND_mm=450,end_clearance_mm=39,retained_normal_load_each_aux_N=10,
              beam_width=3,short_samples=17,dense_traces=[41,81]), search=search, full_replay=result, independent_checks=checks,
             model=dict(mass_kg=15.,mu=MU,CoP_inset_mm=EDGE*1000,continuous_torque_Nm=CAP,
               per_sample_force_component_delta_N=STOP_STEP,foot_reference='ideal world-level geometry and reaction')),
             )


if __name__=='__main__':
    main()
