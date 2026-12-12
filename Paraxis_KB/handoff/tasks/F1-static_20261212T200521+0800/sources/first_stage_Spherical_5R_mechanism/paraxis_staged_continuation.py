"""Join exact wheel/caster modes after the staged foot unload."""

from dataclasses import asdict, replace
from itertools import product
import json

import numpy as np
from scipy.optimize import brentq

import paraxis_contact_connection as c
import paraxis_staged_foot as s
import paraxis_staged_paths as p


def first_left_air(h,unload,law):
    base,sole,cx=p.config(h)
    q,z,pi,_,_=unload[-1]
    seed=s.prepare(p.d,q,pi)
    x0=seed['xyz'][1,3,0]
    theta=seed['angle'][0]
    end=c.flat_terminal()
    target=s.prepare(p.d,end['q'],end['pitch'])['angle'][0]
    e=replace(law,stow_gain=-.22,stow_start=theta-pi,stow_width=.20)
    initial=c.point(q,z,pi,e,sole,cx,('W','E'),air_model='free')
    if not initial:
        return dict(connected=False,reason='first_air_endpoint'),None,None
    finalists=[]
    for hh,dp,dx in product(np.arange(.39,.506,.005),np.deg2rad(np.arange(-12,15,3)),
                            np.arange(-.140,.101,.020)):
        pitch=pi+dp
        ql=p.pose_wheel(0,target,hh,pitch)
        qr=p.at_feet(hh,x0+dx,pitch,0.)
        if ql is None or qr is None:
            continue
        qq=np.stack((ql,qr[1]))
        v=c.point(qq,hh,pitch,e,sole,cx,('WA','E'),air_model='free',clearance=.02)
        if not v or v[3]['forces'][0,2,2]<1.:
            continue
        finalists.append((abs(hh-z)+.33*abs(dx)+.08*abs(dp)+.014*p.score(v[3]),hh,pitch,dx,v))
    finalists.sort(key=lambda v:v[0])
    best=None
    deepest=[]
    for _,hh,pitch,dx,endframe in finalists[:140]:
        row=[initial]
        for u in np.linspace(0.,1.,71)[1:]:
            hnew=z+u*(hh-z)
            pnew=pi+u*(pitch-pi)
            xx=x0+u*dx
            tt=theta+u*(target-theta)
            qq=p.wheel_at(0,hnew,pnew,tt,xx)
            state=c.point(qq,hnew,pnew,e,sole,cx,('W','E'),
                          air_model='free',clearance=.02*u*u)
            if not state:
                break
            row.append(state)
        if len(row)>len(deepest):
            deepest=row
        if len(row)==71:
            row.append(endframe)
            best=row
            break
    if deepest and not best:
        s.m.r2.csv_rows(s.OUT/f'{h}mm_左脚离地最长前段.csv',c.serialize(deepest))
    return dict(connected=best is not None,endpoints=len(finalists),best_prefix_samples=len(deepest),
                prefix_end=None if not deepest else c.serialize(deepest[-1:])[0],
                minimum_final_peak_motor_Nm=min((max(abs(z[-1][3]['motors'])) for z in finalists),default=None),
                best_terminal=None if best is None else c.serialize(best[-1:])[0]),best,e


def opposite_contact(h,previous,law):
    _,sole,cx=p.config(h)
    q,z,pi,_,_=previous[-1]
    seed=s.prepare(p.d,q,pi)
    x0=seed['xyz'][1,3,0]
    target=seed['angle'][0]
    tilt=-.21264464760610746
    candidates=[]
    for hh,pp in product(np.arange(.39,.501,.006),np.deg2rad(np.arange(-15,24,3))):
        ql=p.pose_wheel(0,target,hh,pp)
        qr=p.pose_wheel(0,tilt,hh,pp)
        if ql is None or qr is None:
            continue
        qq=np.stack((ql,qr))
        gg=c.point(qq,hh,pp,law,sole,cx,('WA','EW'),air_model='free',clearance=.02,
                   normal={(1,1):0.},aux={(0,2):1.})
        if not gg:
            continue
        candidate=s.prepare(p.d,qq,pp)
        rx=candidate['xyz'][1,3,0]
        candidates.append((p.score(gg[3]),hh,pp,rx,gg))
    candidates.sort(key=lambda u:u[0])
    for _,hh,pp,rx,touch in candidates[:75]:
        history=[]
        for time in np.linspace(0,1,71):
            q1=p.wheel_at(0,z+time*(hh-z),pi+time*(pp-pi),target,x0+time*(rx-x0))
            ret=c.point(q1,z+time*(hh-z),pi+time*(pp-pi),law,sole,cx,
                        ('WA','E'),air_model='free',clearance=.02)
            if not ret:
                break
            history.append(ret)
        if len(history)==71:
            history.append(touch)
            return dict(connected=True,right_W_touch_h_mm=1000*hh,
                        right_W_touch_pitch_deg=np.rad2deg(pp),candidates=len(candidates)),history
    return dict(connected=False,candidates=len(candidates)),None


def second_release(h,previous,law):
    _,sole,cx=p.config(h)
    q,z,pi,_,_=previous[-1]
    seed=s.prepare(p.d,q,pi)
    left_tilt,right_tilt=seed['angle']
    candidates=[]
    def coords(hh,pp):
        q0=p.pose_wheel(0,left_tilt,hh,pp)
        q1=p.pose_wheel(0,right_tilt,hh,pp)
        if q0 is None or q1 is None:
            return None
        return np.stack((q0,q1))
    for hh in np.arange(.39,.511,.002):
        pitches=np.deg2rad(np.arange(-20.,25.5,1.))
        last=None
        def valve(pp):
            qq=coords(hh,pp)
            if qq is None:
                return np.nan
            st=s.prepare(p.d,qq,pp)
            return s.airborne(st,hh,law,sole,cx,'free',skip=(0,))[0][1]
        for pp in pitches:
            v=valve(pp)
            if not np.isfinite(v):
                last=None
                continue
            if abs(v)<1e-8:
                root=pp
            elif last and last[1]*v<0.:
                root=brentq(valve,last[0],pp,xtol=1e-12)
            else:
                last=(pp,v)
                continue
            qq=coords(hh,root)
            got=c.point(qq,hh,root,law,sole,cx,('WA','EW'),normal={(1,0):0.},air_model='free',clearance=.02)
            if got:
                candidates.append((p.score(got[3]),hh,root,got))
            last=(pp,v)
    candidates.sort(key=lambda x:x[0])
    for _,hh,pp,end in candidates[:35]:
        v=[]
        for t in np.linspace(0,1,61):
            h1=z+t*(hh-z)
            p1=pi+t*(pp-pi)
            left=p.pose_wheel(0,left_tilt,h1,p1)
            right=p.pose_wheel(0,right_tilt,h1,p1)
            if left is None or right is None:
                break
            row=c.point(np.stack((left,right)),h1,p1,law,sole,cx,('WA','EW'),air_model='free',
                        normal={(1,1):0.} if t==0 else {(1,0):0.} if t==1. else None,clearance=.02)
            if not row:
                break
            v.append(row)
        if len(v)==61:
            return dict(connected=True,candidates=len(candidates),end=c.serialize([v[-1]])[0]),v
    return dict(connected=False,candidates=len(candidates)),None


def roll_configuration(h,previous,law):
    _,sole,cx=p.config(h)
    q,z,pi,_,_=previous[-1]
    state=s.prepare(p.d,q,pi)
    left,right=state['angle']
    final=c.flat_terminal()
    final_pitch=final['pitch']
    best=None
    for mid_h,mid_p in product(np.arange(.415,.496,.01),np.deg2rad(np.arange(-2.,18.,3.))):
        frames=[]
        for t in np.linspace(0.,1.,81):
            ori=right+(left-right)*t
            if t<=.5:
                v=2*t
                hh=z+(mid_h-z)*v
                pp=pi+(mid_p-pi)*v
            else:
                v=2*(t-.5)
                hh=mid_h+(.45-mid_h)*v
                pp=mid_p+(final_pitch-mid_p)*v
            q0=p.pose_wheel(0,left,hh,pp)
            q1=p.pose_wheel(0,ori,hh,pp)
            if q0 is None or q1 is None:
                break
            qq=np.stack((q0,q1))
            r=c.point(qq,hh,pp,law,sole,cx,('WA','WA' if t==1. else 'W'),
                      air_model='free',clearance=.02*t*t)
            if not r:
                break
            frames.append(r)
        if len(frames)==81:
            best=frames
            break
    return dict(connected=bool(best),statistics=c.summarize(best) if best else None,
                terminal=None if not best else c.serialize(best[-1:])[0]),best


def load_data():
    path=s.OUT/'分阶段卸载与接地节点.json'
    return json.loads(path.read_text('utf-8')) if path.exists() else {}


def main():
    s.OUT.mkdir(exist_ok=True,parents=True)
    report={}
    for h in (397,450):
        stage,unload,law=c.unload_gate(h)
        record={'unload':stage}
        print(h,'initial',stage,flush=True)
        if unload:
            s.m.r2.csv_rows(s.OUT/f'{h}mm_OC_同落点卸载.csv',c.serialize(unload))
            record['unload']['stats']=c.summarize(unload)
            record['unload']['end']=c.serialize(unload[-1:])[0]
            record['unload']['law']=asdict(law)
            record['left_air'],left,law=first_left_air(h,unload,law)
            print(h,'L',record['left_air'],flush=True)
            if left:
                s.m.r2.csv_rows(s.OUT/f'{h}mm_左脚离地到辅助轮.csv',c.serialize(left))
                record['right_touch'],right=opposite_contact(h,left,law)
                print(h,'R',record['right_touch'],flush=True)
                if right:
                    s.m.r2.csv_rows(s.OUT/f'{h}mm_右主轮首触.csv',c.serialize(right))
                    record['right_release'],back=second_release(h,right,law)
                    if back:
                        s.m.r2.csv_rows(s.OUT/f'{h}mm_右脚卸载.csv',c.serialize(back))
                        record['final'],last=roll_configuration(h,back,law)
                        if last:
                            s.m.r2.csv_rows(s.OUT/f'{h}mm_轮式终点接续.csv',c.serialize(last))
                        print(h,'final',record['final'],flush=True)
                    print(h,'release',record['right_release'],flush=True)
        report[h]=record
        (s.OUT/'OC参考与双侧接地接续.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),'utf-8')


if __name__=='__main__':
    main()
