"""Check sequential cam engagement with separate, fixed left/right indexing."""

from dataclasses import asdict, replace
from itertools import product
import csv
import json

import numpy as np
from scipy.ndimage import minimum_filter

import paraxis_contact_connection as c
import paraxis_staged_continuation as stages
import paraxis_staged_foot as s
import paraxis_staged_paths as p


def scan():
    datum=json.loads((s.OUT/'OC参考与双侧接地接续.json').read_text('utf-8'))['397']
    law=s.Elastic(**datum['unload']['law'])
    with (s.OUT/'397mm_右主轮首触.csv').open(encoding='utf-8-sig') as f:
        endpoint=list(csv.DictReader(f))[-1]
    with (s.OUT/'397mm_OC_同落点卸载.csv').open(encoding='utf-8-sig') as f:
        detach=list(csv.DictReader(f))[-1]
    el,sole,cx=p.config(397)
    z0=float(endpoint['O_mm'])/1000
    pi0=np.deg2rad(float(endpoint['pitch_deg']))
    q0=s.m.orientations(np.deg2rad([[float(endpoint[k]) for k in pair]
                                   for pair in (('q_L1','q_L2'),('q_R1','q_R2'))]))
    start=s.prepare(p.d,q0,pi0)
    lt,rt=start['angle']
    stow=replace(law,stow_gain=-.22,stow_start=rt-np.deg2rad(float(detach['pitch_deg'])),stow_width=.20)
    start_oc=c.oc(start)[1]-pi0
    neutral=s.FOOT_MASS*s.m.G*cx/el.stiffness
    offset=neutral-rt-el.rest
    candidates=[]
    for hz,angle in product(np.arange(.39,.515,.003),np.deg2rad(np.arange(-20.,25.,1.))):
        ql=p.pose_wheel(0,lt,hz,angle); qr=p.pose_wheel(0,rt,hz,angle)
        if ql is None or qr is None:
            continue
        q=np.stack((ql,qr))
        if not p.valid(q,angle):
            continue
        state=s.prepare(p.d,q,angle)
        oc=c.oc(state)[1]-angle
        width=oc-start_oc
        if abs(width)<.045:
            continue
        r=replace(el,schedule_gain=offset,schedule_start=start_oc,schedule_width=width,
                  schedule_source='OC',trigger_world=False,stow_gain=0.)
        laws=(stow,r)
        end=c.point(q,hz,angle,laws,sole,cx,('WA','EW'),air_model=('limit','free'),
                    normal={(1,0):0.},clearance=.02)
        if not end:
            continue
        candidates.append((abs(hz-z0)+.03*abs(angle-pi0),float(hz),float(angle),r,end))
    chosen=None
    furthest=0
    for _,h,angle,r,end in sorted(candidates,key=lambda x:x[0])[:100]:
        rows=[]
        for t in np.linspace(0,1,81):
            hh=z0+t*(h-z0)
            pp=pi0+t*(angle-pi0)
            ql=p.pose_wheel(0,lt,hh,pp); qr=p.pose_wheel(0,rt,hh,pp)
            if ql is None or qr is None:
                break
            norms={(1,1):0.} if t==0. else {(1,0):0.} if t==1. else None
            n=c.point(np.stack((ql,qr)),hh,pp,(stow,r),sole,cx,('WA','EW'),
                      air_model=('limit','free'),normal=norms,clearance=.02)
            if not n:
                break
            rows.append(n)
        furthest=max(furthest,len(rows))
        if len(rows)==81:
            chosen=(rows,r)
            break
    out=dict(candidates=len(candidates),longest_samples=furthest,complete=bool(chosen))
    if not chosen:
        return out
    rows,rightlaw=chosen
    out.update(statistics=c.summarize(rows),end=c.serialize(rows[-1:])[0],
               right_reference=asdict(rightlaw),left_reference=asdict(stow))
    s.m.r2.csv_rows(s.OUT/'397mm_异相参考_右脚零载卸载.csv',c.serialize(rows))
    q,z,pi,_,_=rows[-1]
    # The right cam reaches its shelf with zero spring/gravity mismatch, so it
    # can unload. An ideal hold stop restricts both feet as clearance opens.
    final=c.flat_terminal()
    final_pitch=final['pitch']
    terminal=[]
    for hm,pm in product(np.linspace(.41,.49,9),np.deg2rad(np.arange(0.,22.,3.))):
        after=[]
        for t in np.linspace(0,1,81):
            if t<.5:
                v=2*t
                hh=z+v*(hm-z); pp=pi+v*(pm-pi)
            else:
                v=2*(t-.5)
                hh=hm+v*(.45-hm); pp=pm+v*(final_pitch-pm)
            left=p.pose_wheel(0,lt,hh,pp); right=p.pose_wheel(0,rt+t*(lt-rt),hh,pp)
            if left is None or right is None:
                break
            n=c.point(np.stack((left,right)),hh,pp,(stow,rightlaw),sole,cx,
                      ('WA','WA' if t==1. else 'W'),air_model=('limit','limit'),
                      clearance=.02*t*t)
            if not n or n[3]['foot_gap'][0]<.02-1e-7:
                break
            after.append(n)
        if len(after)==81:
            terminal=after
            break
    out['wheel_terminal_connected']=bool(terminal)
    if terminal:
        s.m.r2.csv_rows(s.OUT/'397mm_异相参考_轮式接续.csv',c.serialize(terminal))
        out['terminal']=c.serialize(terminal[-1:])[0]
        out['terminal_statistics']=c.summarize(terminal)
    return out


def wheel_graph(need=.02):
    """Trace a connected set across independent left/right contact manifold coordinates."""
    meta=json.loads((s.OUT/'左右异相被动接合.json').read_text('utf-8'))
    if not meta['complete']:
        return {}
    e=(s.Elastic(**meta['left_reference']),s.Elastic(**meta['right_reference']))
    _,sole,cx=p.config(397)
    start=meta['end']
    h0=start['O_mm']/1000; p0=np.deg2rad(start['pitch_deg'])
    q0=s.m.orientations(np.deg2rad([[start[k] for k in ('q_L1','q_L2')],
                                    [start[k] for k in ('q_R1','q_R2')]]))
    a=s.prepare(p.d,q0,p0)['angle']
    lt,rt=a
    fp=c.flat_terminal()['pitch']
    # Translate search grid with interpolation between the two anchor poses.
    hd=np.arange(-.048,.0481,.004)
    pd=np.deg2rad(np.arange(-10.,10.1,1.))
    centre=(len(hd)//2,len(pd)//2)
    layers=np.linspace(0,1,25)
    cost=np.full((len(hd),len(pd)),np.inf); cost[centre]=0.
    cover=[]
    snapshots=[]
    def test(u,h,pi,**more):
        lp=p.pose_wheel(0,lt,h,pi)
        rp=p.pose_wheel(0,rt+(lt-rt)*u,h,pi)
        if lp is None or rp is None:
            return None
        q=np.stack((lp,rp))
        out=c.point(q,h,pi,e,sole,cx,('WA','WA' if u>=1.-1e-10 else 'W'),
                    air_model=('limit','limit'),clearance=need*u*u,**more)
        return out
    for u in layers:
        hbase=h0+u*(.45-h0)
        pbase=p0+u*(fp-p0)
        if u>0:
            cost=minimum_filter(cost,size=(7,9),mode='constant',cval=np.inf)
        avail=0
        for ix,iy in np.argwhere(np.isfinite(cost)):
            r=test(u,hbase+hd[ix],pbase+pd[iy])
            if not r:
                cost[ix,iy]=np.inf
            else:
                cost[ix,iy]+=p.score(r[3])+.3*abs(hd[ix])*100+.3*abs(pd[iy])
                avail+=1
        cover.append(avail)
        snapshots.append(cost.copy())
        if not avail:
            break
    output=dict(clearance_mm=need*1000,layers=len(layers),per_layer=cover,connected=False)
    if len(cover)!=len(layers) or not np.isfinite(cost[centre]):
        return output
    index=centre
    pick=[index]
    for cost in snapshots[-2::-1]:
        x,y=index
        x0,x1=max(0,x-3),min(len(hd),x+4)
        y0,y1=max(0,y-4),min(len(pd),y+5)
        small=cost[x0:x1,y0:y1]
        if not np.isfinite(small).any():
            return output
        i,j=np.unravel_index(small.argmin(),small.shape)
        index=(i+x0,j+y0)
        pick.append(index)
    hvec,pvec=np.array([[h0+u*(.45-h0)+hd[i],p0+u*(fp-p0)+pd[j]] for u,(i,j) in zip(layers,pick[::-1])]).T
    search=np.linspace(0,1,145)
    frames=[]
    for u,h,pi in zip(search,np.interp(search,layers,hvec),np.interp(search,layers,pvec)):
        row=test(u,h,pi)
        if not row:
            output['fine_prefix_count']=len(frames)
            return output
        frames.append(row)
    output.update(connected=True,result=c.summarize(frames),end=c.serialize(frames[-1:])[0])
    s.m.r2.csv_rows(s.OUT/f'397mm_双轮至四点轮式_{need*1000:.0f}mm.csv',c.serialize(frames))
    return output


if __name__=='__main__':
    result=scan()
    path=s.OUT/'左右异相被动接合.json'
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
    result['wheel_graph_20']=wheel_graph(.02)
    result['wheel_graph_39']=wheel_graph(.039)
    path.write_text(json.dumps(result,ensure_ascii=False,indent=2),'utf-8')
    print(result,flush=True)
