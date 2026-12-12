"""Solve the entire stored 397 mm contact schedule in one sparse force LP."""

from dataclasses import replace
import csv
import json
import hashlib

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, coo_matrix
from scipy.stats import qmc

import paraxis_staged_foot as s
import paraxis_staged_paths as p
import verify_paraxis_staged as prev
from paraxis_round4_lateral import OUT


FILES=(
('approach','397mm_错步站姿到首轮承载.csv','base','free',0.),
('unload_L','397mm_OC_同落点卸载.csv','left','free',0.),
('lift_L','397mm_左脚离地到辅助轮.csv','left_stow','free',0.),
('touch_R','397mm_右主轮首触.csv','left_stow','free',.02),
('unload_R','397mm_异相参考_右脚零载卸载.csv','both',('limit','free'),.02),
('roll','397mm_双轮至四点轮式_39mm.csv','both',('limit','limit'),0.))


def records():
    summary=json.loads((s.OUT/'左右异相被动接合.json').read_text('utf-8'))
    former=json.loads((s.OUT/'OC参考与双侧接地接续.json').read_text('utf-8'))['397']
    base,sole,cx=p.config(397)
    laws={'base':base,'left':s.Elastic(**former['unload']['law']),
          'left_stow':s.Elastic(**summary['left_reference']),
          'both':(s.Elastic(**summary['left_reference']),s.Elastic(**summary['right_reference']))}
    inputs=[]
    for label,file,kind,air,clear in FILES:
        rows=prev.read(file)
        for i,row in enumerate(rows):
            q,h,pi=prev.config(row)
            config=s.prepare(p.d,q,pi)
            v=i/(len(rows)-1)
            z=.039*v*v if label=='roll' else clear
            mode=(row['mode_L'],row['mode_R'])
            normal={}
            if label=='approach':
                normal[(0,1)]=float(row['L_wheel_N'])
            if label=='unload_L' and i==0:
                normal[(0,1)]=29.43
            if label=='unload_L' and i==len(rows)-1:
                normal[(0,0)]=0.
            if label=='touch_R' and i==len(rows)-1 or label=='unload_R' and i==0:
                normal[(1,1)]=0.
            if label=='unload_R' and i==len(rows)-1:
                normal[(1,0)]=0.
            if label=='roll' and i==len(rows)-1:
                # Hold the terminal geometry while loading the newly contacted right caster.
                terminal=dict(config=config,z=z,normal={(1,2):0.},mode=mode,air=air,
                              law=laws[kind],tag='right_aux_zero',progress=0.,h=h)
                inputs.append(terminal)
                for t in range(1,9):
                    inputs.append(dict(terminal,tag='right_aux_ramp',normal={},progress=t/8))
                continue
            inputs.append(dict(config=config,z=z,normal=normal,mode=mode,air=air,
                               law=laws[kind],tag=label,progress=v,h=h))
    return inputs,sole,cx


def altered(law,k=1.,rest=0.,phase=0.,width=1.,common=False):
    if isinstance(law,tuple):
        if common:
            shared=replace(law[0],schedule_start=(law[0].schedule_start+law[1].schedule_start)/2,
                         schedule_width=(law[0].schedule_width+law[1].schedule_width)/2)
            return altered(shared,k,rest,phase,width)
        return tuple(altered(a,k,rest,phase,width) for a in law)
    return replace(law,stiffness=law.stiffness*k,rest=law.rest+rest,schedule_start=law.schedule_start+phase,
                   schedule_width=law.schedule_width*width)


def assemble(rows,sole,cx,mu,edge,motor,mass,params,width):
    inputs=[]
    for i,r in enumerate(rows):
        hold={(i,2):10. for i in range(2)} if r['tag']=='right_aux_ramp' and i==len(rows)-1 else None
        obj=s.statics(r['config'],r['h'],altered(r['law'],**params),sole,cx,r['mode'],normal=r['normal'],
                      clearance=r['z'],mu=mu,edge=edge,motor_limit=motor,air_model=r['air'],
                      aux=hold,matrix=True,system_mass=mass,half_width=width/2,
                      body_sole=r.get('body_sole',False))
        if obj is None:
            return None,i
        inputs.append(obj)
    return inputs,None


def couple(data,bn,bt):
    a=block_diag([x['eq'] for x in data],format='csr')
    u=block_diag([x['ub'] for x in data],format='csr')
    dims=[len(x['bounds']) for x in data]
    offsets=np.r_[0,np.cumsum(dims)]
    ri=[]; co=[]; vv=[]; rhs=[]
    from scipy.sparse import vstack
    for i in range(len(dims)-1):
        x=data[i]['force'].reshape(18,dims[i])
        y=data[i+1]['force'].reshape(18,dims[i+1])
        for j in range(18):
            if not (x[j].any() or y[j].any()):
                continue
            ix=np.flatnonzero(x[j]); iy=np.flatnonzero(y[j])
            for sign in (-1,1):
                rr=len(rhs); rhs.append(bn if j%3==2 else bt)
                ri.extend([rr]*(len(ix)+len(iy)))
                co.extend((offsets[i]+ix).tolist()); co.extend((offsets[i+1]+iy).tolist())
                vv.extend((sign*x[j,ix]).tolist()); vv.extend((-sign*y[j,iy]).tolist())
    q=coo_matrix((vv,(ri,co)),shape=(len(rhs),int(offsets[-1]))).tocsr()
    u=vstack((u,q))
    c=np.zeros(offsets[-1]); c[offsets[1:]-1]=1.
    result=linprog(c,A_ub=u,b_ub=np.r_[np.concatenate([i['u'] for i in data]),rhs],
                   A_eq=a,b_eq=np.concatenate([i['b'] for i in data]),
                   bounds=[u for x in data for u in x['bounds']],method='highs')
    return result,offsets


def summarize(data,x,offset,rows,mu,sole,width):
    results=[]
    for i,r in enumerate(data):
        v=x[offset[i]:offset[i+1]]
        fx=np.einsum('abcd,d->abc',r['force'],v)
        nz=fx[:,0,2,None]
        cx=np.divide(r['cop']@v,nz,out=np.full((2,2),np.nan),where=nz>1e-8)
        utilize=np.zeros(6)
        zs=fx.reshape(6,3)
        utilize=np.divide(np.linalg.norm(zs[:,:2],axis=1),mu*zs[:,2],out=utilize,where=zs[:,2]>1e-8)
        final=-(r['m_motor']@v+r['g_motor'])
        details=dict(step=i,stage=rows[i]['tag'],progress=rows[i]['progress'],height_mm=1000*rows[i]['h'],
                     friction_use=float(utilize.max()),loaded_sole_min_CoP_mm=float(1000*np.nanmin(
                        np.minimum(np.minimum(sole[0]+cx[:,0],sole[1]-cx[:,0]),width/2-abs(cx[:,1])))) if np.isfinite(cx).any() else None)
        st=rows[i]['config']
        contact_xy=[pt for lg,typ,pt in r['contact_blocks'] if fx[lg,typ,2]>1e-6]
        details.update(pitch_deg=np.rad2deg(st['pitch']),com_X_mm=1000*r['com'][0],
                       com_Y_mm=1000*r['com'][1],com_Z_mm=1000*(r['com'][2]+rows[i]['h']),
                       geometric_support_margin_mm=1000*s.m.geometric_margin(contact_xy,r['com'][:2]))
        for lg,leg in enumerate('LR'):
            details[f'{leg}_mode']=rows[i]['mode'][lg]
            for group in range(2):
                details[f'q_{leg}{group+1}']=np.rad2deg(st['q'][lg,group,0])
                details[f'theta_{leg}{group+1}_deg']=np.rad2deg(st['q'][lg,group,1])
            details[f'{leg}_foot_world_deg']=np.rad2deg(r['angles'][lg])
            details[f'{leg}_foot_relative_to_CPE_deg']=np.rad2deg(r['angles'][lg]-st['angle'][lg])
            details[f'{leg}_wheel_gap_mm']=1000*r['wheel_gap'][lg]
            details[f'{leg}_aux_gap_mm']=1000*r['caster_gap'][lg]
            details[f'{leg}_wheel_lateral_mm']=1000*st['w'][lg,1]
            details[f'{leg}_drive_Nm']=np.dot(st['n'][lg],np.cross(st['w'][lg]-st['xyz'][lg,4],fx[lg,1]))
            for j,c in enumerate('EWA'):
                for k,t in enumerate('xyz'):
                    details[f'{leg}{c}_F{t}_N']=fx[lg,j,k]
            details[f'{leg}_cop_x_mm']=1000*cx[lg,0]
            details[f'{leg}_cop_y_mm']=1000*cx[lg,1]
            details[f'{leg}_spring_Nm']=r['spring_foot'][lg]
            details[f'{leg}_stop_Nm']=r['stop_foot'][lg]
            details[f'{leg}_clearance_mm']=1000*r['foot_gap'][lg]
        for j in range(8):
            details[f'M{j+1}_Nm']=final[j]
            details[f'M{j+1}_contact_Nm']=-(r['m_motor']@v)[j]
            details[f'M{j+1}_elastic_Nm']=-r['reference_motor'][j]
            details[f'M{j+1}_gravity_Nm']=-r['gravity_motor'][j]
            details[f'M{j+1}_stop_Nm']=-r['stop_motor'][j]
            details[f'M{j+1}_angle_rel_deg']=np.rad2deg(st['phi'].reshape(-1)[j])
        results.append(details)
    return results


def solve(rows,sole,cx,mu=.50,edge=.003,motor=11.16,mass=15.,params=None,bn=2.5,bt=2.5,width=.10):
    data,i=assemble(rows,sole,cx,mu,edge,motor,mass,params or {},width)
    if data is None:
        return dict(status='geometry',frame=i),None
    sol,idx=couple(data,bn,bt)
    if not sol.success:
        no=[]
        for i,r in enumerate(data):
            v=linprog(np.zeros(len(r['bounds'])),A_ub=r['ub'],b_ub=r['u'],
                      A_eq=r['eq'],b_eq=r['b'],bounds=r['bounds'],method='highs')
            if not v.success:
                no.append(i)
        return dict(status='force',pointwise_failed=len(no),first_failed_frame=no[:10]),None
    rows=summarize(data,sol.x,idx,rows,mu,sole,width)
    counts=[x['loaded_sole_min_CoP_mm'] for x in rows if x['loaded_sole_min_CoP_mm'] is not None]
    maximum=lambda tag:max(abs(x[f'M{j+1}{tag}_Nm']) for x in rows for j in range(8))
    return dict(status='pass',frames=len(rows),joint_peak=maximum(''),elastic_peak=maximum('_elastic'),
                stop_peak=maximum('_stop'),CoP_min_mm=min(counts),friction_peak=max(x['friction_use'] for x in rows),
                min_terminal_aux_N=min(rows[-1]['LA_Fz_N'],rows[-1]['RA_Fz_N'])),rows


def make_dense(rows):
    dense=[]
    for a,b in zip(rows,rows[1:]):
        dense.append(a)
        if a['tag']!=b['tag'] or a['mode']!=b['mode'] or a['tag'] in ('right_aux_zero','right_aux_ramp'):
            continue
        qa=a['config']['q']; qb=b['config']['q']; h=.5*(a['h']+b['h'])
        pi=.5*(a['config']['pitch']+b['config']['pitch'])
        theta=(qa+qb)/2
        # Re-solve the active contact equalities, preserving the planted
        # coordinate x where a foot remains in contact.
        qs=[]
        g_mid=(a['config']['angle']+b['config']['angle'])/2
        for index,mode in enumerate(a['mode']):
            if 'W' in mode:
                qr=p.pose_wheel(0,g_mid[index],h,pi)
            elif 'E' in mode:
                fx=(a['config']['xyz'][index,3,0]+b['config']['xyz'][index,3,0])/2
                shape=p.at_feet(h,fx,pi,0.)
                qr=None if shape is None else shape[index]
            else:
                qr=theta[index]
            if qr is None:
                return None
            qs.append(qr)
        normal={g:(a['normal'][g]+b['normal'][g])/2 for g in a['normal'].keys() & b['normal'].keys()}
        dense.append(dict(a,h=h,config=s.prepare(p.d,np.array(qs),pi),z=(a['z']+b['z'])/2,
                          progress=(a['progress']+b['progress'])/2,normal=normal))
    return dense+[rows[-1]]


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    rows,sole,cx=records()
    results={}
    valid=[]
    cases=[('base',{}),('cop5',{'edge':.005}),('mu45',{'mu':.45}),
           ('mu40',{'mu':.40}),('mu42',{'mu':.42}),
           ('lower_motor',{'motor':10.5}),('mass12',{'mass':12}),('mass14',{'mass':14}),('mass16',{'mass':16}),
           ('mass18',{'mass':18}),('mass20',{'mass':20}),('back_com',{'cx':-.055}),('front_com',{'cx':.010}),
           ('stiff_plus7',{'params':{'k':1.07}}),('stiff_minus7',{'params':{'k':.93}}),
           ('preload_plus3deg',{'params':{'rest':np.deg2rad(3)}}),
           ('preload_minus3deg',{'params':{'rest':np.deg2rad(-3)}}),
           ('phase_plus1deg',{'params':{'phase':np.deg2rad(1)}}),
           ('phase_minus1deg',{'params':{'phase':np.deg2rad(-1)}}),
           ('wider_15pct',{'params':{'width':1.15}}),('common_left_right',{'params':{'common':True}}),
           ('sole_width110_CoP5',{'width':.110,'edge':.005,'mu':.45}),
           ('sole_heel100_CoP5',{'extra_sole':(.100,.09),'edge':.005,'mu':.45}),
           ('sole_width110_heel100_joint',{'extra_sole':(.100,.09),'width':.110,'edge':.005,'mu':.45,'motor':10.75})]
    for tag,kwargs in cases:
        kw=kwargs.copy()
        res,sol=solve(rows,kw.pop('extra_sole',sole),kw.pop('cx',cx),**kw)
        results[tag]=res
        print(tag,res,flush=True)
        if sol:
            valid.append((tag,sol))
    dense=make_dense(rows)
    if dense is not None:
        res,solution=solve(dense,sole,cx)
        results['dense']=res
        if solution:
            valid.append(('dense',solution))
    for tag,sol in valid:
        if tag in ('base','dense','mu45','mu42','mu40') or tag.startswith('sole_'):
            s.m.r2.csv_rows(OUT/f'397mm_联合力分配_{tag}.csv',sol)
        if tag=='dense':
            s.m.r2.csv_rows(OUT/'397mm_准静态逆序复算.csv',
                           [dict(r,step=i,original_step=r['step']) for i,r in enumerate(reversed(sol))])
    original={a[1]:hashlib.sha256((s.OUT/a[1]).read_bytes()).hexdigest() for a in FILES}
    (OUT/'397mm_联合力分配与鲁棒性.json').write_text(json.dumps(dict(cases=results,original_sha256=original),
                                                 ensure_ascii=False,indent=2),'utf-8')
    mass_cases={str(m):results['base' if m==15 else f'mass{m}'] for m in (12,15,18,20)}
    (OUT/'397mm_整机质量预算复算.json').write_text(json.dumps(mass_cases,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
