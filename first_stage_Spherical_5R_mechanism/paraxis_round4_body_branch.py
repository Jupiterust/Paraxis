"""Attempt to extend the existing level-chassis 450 mm handover on its own contact constraints."""

import csv
from itertools import product
import json

import numpy as np
from scipy.optimize import linprog

import paraxis_round4_lateral as l
import paraxis_round4_joint as j
import paraxis_contact_connection as c
import paraxis_staged_paths as p
import paraxis_staged_foot as s
import verify_paraxis_staged as previous


def main():
    original=previous.read('机身水平参考_重新优化.csv')
    el=s.Elastic(1.,0.,0.,0.,body=1.)
    _,sole,cx=p.config(450)
    q,h,pi=previous.config(original[-1])
    state=s.prepare(p.d,q,pi)
    left=state['angle'][0]
    x=state['xyz'][1,3,0]
    init=s.statics(state,h,el,sole,cx,('EW','E'),normal={(0,1):29.43},body_sole=True)
    def fixed_x(height):
        s0=p.d.radius-h-p.d.wheel_ratio*p.d.lengths[2]*np.sin(left)
        s1=p.d.radius-height-p.d.wheel_ratio*p.d.lengths[2]*np.sin(left)
        oc=p.d.lengths[0]
        if max(abs(s0),abs(s1))>=oc:
            return None
        return x+np.sqrt(oc**2-s0**2)-np.sqrt(oc**2-s1**2)
    related=[]
    valid=[]
    for hh in np.arange(.385,.52,.002):
        xx=fixed_x(hh)
        if xx is None:
            continue
        a=p.wheel_at(0,hh,0.,left,xx)
        if not p.valid(a,0.):
            continue
        st=s.prepare(p.d,a,0.)
        stat=s.statics(st,hh,el,sole,cx,('EW','E'),body_sole=True,optimize=(0,0,-1))
        if stat:
            related.append((stat['forces'][0,0,2],hh,xx))
        end=c.point(a,hh,0.,el,sole,cx,('EW','E'),normal={(0,0):0.},aux={(0,1):29.43},body_sole=True)
        if end:
            valid.append((abs(hh-h),hh,xx))
    first=None
    for _,hh,xx in sorted(valid)[:25]:
        chain=[]
        for t in np.linspace(0,1,101):
            z=h+t*(hh-h)
            q=p.wheel_at(0,z,0.,left,fixed_x(z))
            normal={(0,1):29.43} if t==0 else {(0,0):0.} if t==1 else None
            node=c.point(q,z,0.,el,sole,cx,('EW','E'),normal=normal,body_sole=True,aux={(0,1):29.43})
            if not node:
                break
            chain.append(node)
        if len(chain)==101:
            first=chain
            break
    res=dict(existing=bool(init),unload_nodes=len(valid),geometry_feasible=len(related),
             minimum_left_foot_N=min((x[0] for x in related),default=None),first_connected=bool(first))
    if first:
        s.m.r2.csv_rows(l.OUT/'P2_水平机身_首轮承载至左脚卸载.csv',c.serialize(first))
        res['unload']=c.summarize(first)
        res['left_caster_gap_at_zero_foot_N_mm']=1000*first[-1][3]['caster_gap'][0]
        coupled=[]
        for i,(qq,zz,aa,stat,modes) in enumerate(first):
            normal={(0,1):29.43} if i==0 else {(0,0):0.} if i==len(first)-1 else {}
            coupled.append(dict(config=s.prepare(p.d,qq,aa),z=0.,normal=normal,mode=modes,air='body',
                                law=el,tag='level_unload',progress=i/(len(first)-1),h=zz,body_sole=True))
        res['coupled_friction_sweep']={}
        for mu in (.50,.55,.60):
            data,missing=j.assemble(coupled,sole,cx,mu,.003,11.16,15.,{},.10)
            if data is None:
                res['coupled_friction_sweep'][str(mu)]={'first_geometry_mismatch':missing}
                continue
            for pnt in data:
                pnt['ub']=np.vstack((pnt['ub'],-pnt['force'][0,1,2]))
                pnt['u']=np.r_[pnt['u'],-29.43]
            opt,offset=j.couple(data,2.5,2.5)
            note={'pass':bool(opt.success)}
            if opt.success:
                sol=j.summarize(data,opt.x,offset,coupled,mu,sole,.10)
                s.m.r2.csv_rows(l.OUT/f'P2_水平机身_联合接触力_mu{int(mu*100)}.csv',sol)
                note['peak_Nm']=max(abs(x[f'M{j+1}_Nm']) for x in sol for j in range(8))
            else:
                bad=[i for i,x in enumerate(data) if not linprog(np.zeros(len(x['bounds'])),A_ub=x['ub'],b_ub=x['u'],
                                                               A_eq=x['eq'],b_eq=x['b'],bounds=x['bounds'],
                                                               method='highs').success]
                note.update(pointwise_failed=len(bad),first_failed=bad[:8])
            res['coupled_friction_sweep'][str(mu)]=note
        pp,hh,_,_,_=first[-1]
        start=s.prepare(p.d,pp,0.)
        x0=start['xyz'][1,3,0]
        row=c.flat_terminal()
        theta=s.prepare(p.d,row['q'],row['pitch'])['angle'][0]
        reaches=[]
        for h2,dx in product(np.arange(.40,.51,.005),np.arange(-.11,.13,.015)):
            a=p.wheel_at(0,h2,0.,theta,x0+dx)
            r=c.point(a,h2,0.,el,sole,cx,('WA','E'),body_sole=True,air_model='body',clearance=.02,
                      aux={(0,2):1.})
            if r:
                reaches.append((abs(h2-hh)+.2*abs(dx),h2,dx,r))
        res['LA_nodes']=len(reaches)
        for _,h2,dx,last in sorted(reaches,key=lambda x:x[0])[:35]:
            chain=[]
            for t in np.linspace(0,1,101):
                z=hh+t*(h2-hh)
                a=p.wheel_at(0,z,0.,left+t*(theta-left),x0+t*dx)
                rr=c.point(a,z,0.,el,sole,cx,('W','E'),body_sole=True,air_model='body',clearance=.02*t*t)
                if not rr:
                    break
                chain.append(rr)
            if len(chain)==101:
                chain.append(last)
                res['LA_connected']=c.summarize(chain)
                s.m.r2.csv_rows(l.OUT/'P2_水平机身_左脚离地到辅助轮.csv',c.serialize(chain))
                break
        # Permit small pitch to test a seam into the existing stow route once
        # the left sole has unloaded. Right E remains anchored in world.
        older, sole397, cx397=j.records()
        res['bridge_to_397']={'tested_snapshots':0,'geometry_pass_paths':0,'joint_connected':False}
        bridge=res['bridge_to_397']
        q0,h0,_,_,_=first[-1]
        s0=s.prepare(p.d,q0,0.)
        bridge['initial_aux_gap_mm']=1000*(s0['a'][0,2]+h0)
        for ix in (181,185,195,205,216):
            end=older[ix]
            sx=end['config']
            if end['mode']!=('W','E'):
                continue
            chain=[]
            max_pitch=max(abs(sx['pitch']),np.deg2rad(2.))
            for v in np.linspace(0,1,81):
                z=h0+v*(end['h']-h0)
                pitch=v*sx['pitch']
                tilt=(1-v)*s0['angle'][0]+v*sx['angle'][0]
                pos=(1-v)*s0['xyz'][1,3,0]+v*sx['xyz'][1,3,0]
                x=p.wheel_at(0,z,pitch,tilt,pos)
                bridge['tested_snapshots']+=1
                if not p.valid(x,pitch):
                    break
                chain.append(dict(end,config=s.prepare(p.d,x,pitch),h=z,air=('limit','free'),z=end['z']*v*v,
                                  tag='level_to_397_bridge',progress=v,normal={}))
            if len(chain)!=81:
                continue
            bridge['geometry_pass_paths']+=1
            matrix,fail=j.assemble(chain,sole397,cx397,.50,.003,11.16,15.,{},.10)
            if matrix is None:
                bridge['last_failed_geometry_sample']=fail
                continue
            info,off=j.couple(matrix,2.5,2.5)
            if not info.success:
                continue
            bridge['last_local_only_candidate']={'match_sample':ix,'max_pitch_deg':np.rad2deg(max_pitch)}
            # At the seam also match the original air mode and keep the same
            # supporting-foot and wheel boundary loads from the prior stage.
            left,right=first[-1][3]['forces'][0,1,2],first[-1][3]['forces'][1,0,2]
            chain[0]['normal']={(0,1):left,(1,0):right}
            complete=chain+older[ix:]
            info,solution=j.solve(complete,sole397,cx397)
            if solution is not None:
                bridge.update(joint_connected=True,notes=info,match_sample=ix,
                              start_layout='397 symmetric foot and spring; separate from 450 rearward-foot calculation')
                s.m.r2.csv_rows(l.OUT/'P2_水平机身_接入397候选.csv',solution)
                break
    # Four grounded wheels determine the shape in world; check motor phase
    # feasibility under the chosen level body instead of imposing pitch 19 deg.
    ang=s.prepare(p.d,c.flat_terminal()['q'],c.flat_terminal()['pitch'])['angle'][0]
    ql=p.pose_wheel(0,ang,.450,0.)
    if ql is not None:
        raw=np.stack((ql,ql))
        result=s.prepare(p.d,raw,0.)
        res['level_450_wheel_min_angle_window_deg']=float(abs(np.rad2deg(result['phi'])).max())
        res['level_450_endpoint_valid']=bool(c.point(raw,.450,0.,el,sole,cx,('WA','WA'),
                                         body_sole=True,air_model='body',clearance=.039))
    (l.OUT/'P2_水平机身接续.json').write_text(json.dumps(res,ensure_ascii=False,indent=2),'utf-8')
    print(res,flush=True)


if __name__=='__main__':
    main()
