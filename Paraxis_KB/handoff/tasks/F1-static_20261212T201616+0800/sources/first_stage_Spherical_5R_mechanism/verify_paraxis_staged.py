"""Independent replay, force/CoP margin sweep and virtual-work checks."""

import csv
import json

import numpy as np

import paraxis_asymmetric_release as a
import paraxis_contact_connection as c
import paraxis_staged_foot as s
import paraxis_staged_paths as p


def config(row):
    q=s.m.orientations(np.deg2rad([[float(row[k]) for k in (f'q_{leg}1',f'q_{leg}2')] for leg in 'LR']))
    h=float(row['O_mm'])/1000
    pi=np.deg2rad(float(row['pitch_deg']))
    return q,h,pi


def read(name):
    with (s.OUT/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def verify_potential(st,law):
    theta=np.array([-.04,.15])
    e=law if isinstance(law,tuple) else (law,law)
    ref,J=s.reference(st,law)
    stiffness=np.array([x.stiffness for x in e])
    rest=np.array([x.rest for x in e])
    def V(q):
        reference,_=s.reference(s.prepare(p.d,q,st['pitch']),law)
        return np.sum(stiffness*(theta-reference-rest)**2/2)
    predicted=stiffness[:,None]*(theta-ref-rest)[:,None]*J
    directional=[]
    for leg in range(2):
        for g in range(4):
            q=st['q'].copy()
            q[leg,g//2,g%2]+=1e-6
            v=V(q)
            q[leg,g//2,g%2]-=2e-6
            directional.append(abs(-(v-V(q))/2e-6-predicted[leg,g]))
    return max(directional)


def main():
    meta=json.loads((s.OUT/'左右异相被动接合.json').read_text('utf-8'))
    out=json.loads((s.OUT/'OC参考与双侧接地接续.json').read_text('utf-8'))['397']
    base,sole,cm=p.config(397)
    left=s.Elastic(**out['unload']['law'])
    law=(s.Elastic(**meta['left_reference']),s.Elastic(**meta['right_reference']))
    cases=[
      ('错步到首轮加载','397mm_错步站姿到首轮承载.csv',base,'free',0.),
      ('左脚卸载','397mm_OC_同落点卸载.csv',left,'free',0.),
      ('左脚抬起及左辅助轮触地','397mm_左脚离地到辅助轮.csv',law[0],'free',0.),
      ('右主轮零载接地','397mm_右主轮首触.csv',law[0],'free',.02),
      ('右脚卸载','397mm_异相参考_右脚零载卸载.csv',law,('limit','free'),.02),
      ('右辅助轮接地','397mm_双轮至四点轮式_39mm.csv',law,('limit','limit'),0.)]
    values=[]
    summary={}
    tracked=[]
    prior=None
    anchor_errors=[]
    previous=None
    grad_error=[]
    for label,name,model,air,clear in cases:
        if not (s.OUT/name).is_file():
            continue
        data=read(name)
        result=[]
        for i,row in enumerate(data):
            q,hh,pi=config(row)
            tau=i/(len(data)-1)
            v=.039*tau**2 if name.endswith('_39mm.csv') else clear
            st=s.prepare(p.d,q,pi)
            old_modes=(row['mode_L'],row['mode_R'])
            normal={(0,0):0.} if name.endswith('同落点卸载.csv') and i==len(data)-1 else {}
            if name.endswith('零载卸载.csv') and i==len(data)-1:
                normal[(1,0)]=0.
            # Preserve all load targets at original takeover and hold the original
            # new-wheel zero load at the right touch seam.
            if name.endswith('到首轮承载.csv'):
                normal[(0,1)]=float(row['L_wheel_N'])
            if name.endswith('同落点卸载.csv') and i==0:
                normal[(0,1)]=29.43
            if name.endswith('右主轮首触.csv') and i==len(data)-1:
                normal[(1,1)]=0.
            if name.endswith('零载卸载.csv') and i==0:
                normal[(1,1)]=0.
            kwargs=dict(normal=normal,clearance=v,air_model=air)
            baseline=s.statics(st,hh,model,sole,cm,old_modes,**kwargs)
            if baseline is None:
                continue
            notes={}
            for mu,edge in ((.50,.003),(.50,.005),(.45,.005)):
                rr=s.statics(st,hh,model,sole,cm,old_modes,mu=mu,edge=edge,**kwargs)
                notes[f'mu{mu}_edge{int(edge*1000)}']=rr is not None
            if i in (0,len(data)//2,len(data)-1):
                grad_error.append(verify_potential(st,model))
            rr=baseline
            for step in (2.5,5.,10.,20.,50.):
                track=s.statics(st,hh,model,sole,cm,old_modes,mu=.5,edge=.003,
                                prior_normal=prior,normal_step=step,**kwargs)
                if track:
                    break
            if track:
                delta=float(np.max(abs(track['forces'][...,2]-prior))) if prior is not None else 0.
                prior=track['forces'][...,2]
                tracked.append(dict(stage=label,progress=tau,h_mm=hh*1000,step_used=step,normal_difference_N=delta,
                    **{f'{leg}{typ}_N':prior[n,j] for n,leg in enumerate('LR') for j,typ in enumerate('EWA')}))
            detail=dict(stage=label,progress=tau,h_mm=1000*hh,**notes)
            for lg,leg in enumerate('LR'):
                for j,typ in enumerate(('E','W','A')):
                    for k,axis in enumerate('xyz'):
                        detail[f'{leg}{typ}_F{axis}_N']=rr['forces'][lg,j,k]
                detail.update({f'{leg}_stop_Nm':rr['reactions'][lg],f'{leg}_CoP_x_mm':1000*rr['cop'][lg,0],
                               f'{leg}_CoP_y_mm':1000*rr['cop'][lg,1],
                               f'{leg}_floor_gap_mm':1000*rr['foot_gap'][lg],
                               f'{leg}_relative_pitch_deg':np.rad2deg(st['angle'][lg]-rr['psi'][lg])})
            detail.update({f'M{k+1}_Nm':m for k,m in enumerate(rr['motors'])})
            detail.update({f'elastic_M{k+1}_Nm':m for k,m in enumerate(rr['spring_motor'])})
            values.append(detail)
            result.append(rr)
            if i==0 and previous is not None:
                anchor_errors.append(dict(stage=label,h_mm=1000*abs(hh-previous[1]),
                                          pitch_deg=np.rad2deg(abs(pi-previous[2])),
                                          phase_deg=np.rad2deg(abs(q-previous[0]).max())))
            if i==len(data)-1:
                previous=(q,hh,pi)
        summary[label]=dict(samples=len(data),rechecked=len(result),
                             reserve={k:sum(x[k] for x in values if x['stage']==label) for k in notes} if result else {},
                             motor_peak_Nm=float(max(abs(r['motors']).max() for r in result)) if result else None)
    summary['seams']=anchor_errors
    summary['max_virtual_work_fd_residual']=max(grad_error)
    term=c.flat_terminal()
    st=s.prepare(p.d,term['q'],term['pitch'])
    comparison={}
    for model,clear in (('free',0.),('horizontal',.039),('limit',.02),('limit',.039)):
        angles,load,_,curv,gap=s.airborne(st,.450,law,sole,cm,model,clear)
        comparison[f'{model}_{clear}']=dict(world_pitch_deg=np.rad2deg(angles).tolist(),reaction_Nm=load.tolist(),
                                             clearance_mm=(1000*gap).tolist(),curvature=curv.tolist())
    cand=s.statics(st,.45,law,sole,cm,('WA','WA'),air_model='limit',clearance=.039,aux={(0,2):10.,(1,2):10.})
    before=s.statics(st,.45,law,sole,cm,('WA','W'),air_model='limit',clearance=.039)
    comparison['auxiliary_load_onset']=bool(before)
    if cand:
        comparison['terminal_aux_10N']=dict(peak_Nm=float(abs(cand['motors']).max()),
                              support_margin_mm=1000*cand['margin'],loads_N=cand['forces'][...,2].tolist())
    summary['terminal_stow']=comparison
    summary['normal_ramp']=dict(frames=len(tracked),max_change_N=max(x['normal_difference_N'] for x in tracked))
    s.m.r2.csv_rows(s.OUT/'397mm_法向交接连续分配.csv',tracked)
    s.m.r2.csv_rows(s.OUT/'397mm_阶段接触力_八电机_裕量复核.csv',values)
    print(summary,flush=True)
    (s.OUT/'正逆路径与裕量复算.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
