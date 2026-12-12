"""Search Paraxis scheme B with a rigid planar caster bracket near C."""

import argparse
import json

import numpy as np
from scipy.stats import qmc

import search_footwheel as k
from screen_planar_stance import cross, intersect_from_origin, norm, segment_radius


OUT = k.ROOT / "足轮双构型联合优化" / "方案B"
BOUNDS = np.vstack((k.BOUNDS, [-100,100], [25,75]))
BOUNDS[8] = [-35,45]  # sweep domain for the preference, not a fixed wheel orientation
STATIC_MARGIN = 25.0  # first-pass fore/aft margin in mm
MIN_DRIVE_SHARE = .55  # first-pass total normal load on the two drive wheels


def wheel_support(w, a):
    """Sagittal support and total drive-wheel normal load divided by weight."""
    span=w[...,0]-a[...,0]
    share=np.divide(-a[...,0],span,out=np.full_like(span,np.nan),where=abs(span)>1e-9)
    opposite=w[...,0]*a[...,0]<0
    margin=np.where(opposite,np.minimum(abs(w[...,0]),abs(a[...,0])),
                    -np.minimum(abs(w[...,0]),abs(a[...,0])))
    return margin,share


def caster_point(params, pose):
    c,_,_,e=pose
    u=(e-c)/np.maximum(norm(e-c)[...,None],1e-12)
    n=np.stack((-u[...,1],u[...,0]),axis=-1)
    return c+params[...,10,None]*u+params[...,12,None]*n


def evaluate(params, pose, pitch):
    """Evaluate contact with a rigid caster and check the two radial wheel envelopes."""
    c,d,p,e=pose
    ev=k.evaluate(params[...,:10],pose,pitch,True)
    a=caster_point(params,pose)
    aw=k.rotate(a,pitch)
    r=params[...,11]
    caster_height=r-aw[...,1]
    height=np.maximum(ev['H'],caster_height)
    rise=height-ev['H']
    w=c+params[...,6,None]*(e-c)
    da=d*(k.ARM_START/params[...,1])[...,None]
    clear=np.minimum.reduce((ev['min_clear'],norm(a)-k.MOTOR_RADIUS-r,
                             norm(a-e)-r-k.FOOT_RADIUS,norm(a-w)-r-params[...,5],
                             segment_radius(d-a,p-a)-r-k.LINK_RADIUS,
                             segment_radius(da-a,d-a)-r-k.LINK_RADIUS,
                             k.seg_distance(c,a,da,d)-2*k.LINK_RADIUS,
                             k.seg_distance(c,a,d,p)-2*k.LINK_RADIUS))
    ev.update(H=height,foot_gap=ev['foot_gap']+rise,wheel_gap=ev['wheel_gap']+rise,
              caster_gap=height-caster_height,min_clear=clear,caster=aw,
              H_w=ev['H']-ev['wheel_gap'],H_e=ev['H']-ev['foot_gap'],H_a=caster_height)
    return ev


def endpoints(params, heading):
    oc,od,_,_,t,r,s,h,tilt,pitch,a,ra=params.T
    ce,pd,_,d_side,p_side=k.constants(params[:,:10])
    u=np.stack((heading*np.cos(np.deg2rad(tilt)),np.sin(np.deg2rad(tilt))),axis=-1)
    z=r-h-s*ce*u[:,1]
    root_sq=oc**2-z**2
    b=(ra-h-z-a*u[:,1])/u[:,0]
    mounted=(abs(b)<=120)&(np.hypot(a,b)<=140)&(root_sq>0)
    for branch in (-1,1):
        c_world=np.stack((branch*np.sqrt(np.maximum(0,root_sq)),z),axis=-1)
        w=c_world+(s*ce)[:,None]*u
        caster=c_world+a[:,None]*u+b[:,None]*np.stack((-u[:,1],u[:,0]),axis=-1)
        margin,share=wheel_support(w,caster)
        earth=(r+(1-s)*ce*u[:,1]-k.FOOT_RADIUS>=20-1e-9)
        feasible=mounted&earth&(margin>=STATIC_MARGIN)&(share>=MIN_DRIVE_SHARE)
        ids=np.flatnonzero(feasible)
        if not len(ids):
            continue
        q=np.column_stack((params[ids],b[ids]))
        c=k.rotate(c_world[ids],-pitch[ids])
        e=c+k.rotate(ce[ids,None]*u[ids],-pitch[ids])
        p=c+t[ids,None]*(e-c)
        d,ok=intersect_from_origin(p,od[ids],pd[ids],d_side[ids])
        gamma=np.stack((k.azimuth(c),k.azimuth(d)),axis=-1)
        need=np.maximum(k.arm_margin(gamma),k.arm_margin(q[:,2:4]))
        keep=ok&(cross(d-c,p-c)*p_side[ids]>1e-8)&(need<=60)
        q=q[keep]; pose=tuple(v[keep] for v in (c,d,p,e))
        if not len(q):
            continue
        stand=evaluate(q,k.standing(q[:,:10]),0)
        wheel=evaluate(q,pose,q[:,9])
        valid=(stand['min_clear']>=0)&(stand['wheel_gap']>0)&(stand['caster_gap']>0)&(stand['transmission']>1)
        valid &= (wheel['min_clear']>=0)&(wheel['foot_gap']>=20-1e-8)&(wheel['transmission']>1)
        clear=np.minimum(stand['min_clear'],wheel['min_clear'])
        data=np.column_stack((q,gamma[keep],need[keep],margin[ids][keep],share[ids][keep],
                              wheel['foot_gap'],clear,w[ids,0][keep],caster[ids,0][keep]))
        yield data,valid


def walking(params):
    need=np.zeros(len(params)); clearance=np.full(len(params),np.inf)
    ok=np.ones(len(params),dtype=bool)
    for distance in np.linspace(-100,100,21):
        target=np.broadcast_to([distance,-750],(len(params),2))
        pose,regular=k.inverse(params[:,:10],target)
        status=evaluate(params,pose,0)
        gamma=np.stack((k.azimuth(pose[0]),k.azimuth(pose[1])),axis=-1)
        need=np.maximum(need,k.arm_margin(gamma)); clearance=np.minimum(clearance,status['min_clear'])
        ok &= regular&(status['wheel_gap']>0)&(status['caster_gap']>0)&(status['min_clear']>=0)&(status['transmission']>1)
    return ok,need,clearance


def screen(designs):
    counts=np.zeros((4,3),dtype=int); result=[]
    for lo in range(0,len(designs),32768):
        for side in (1,-1):
            for data,valid in endpoints(designs[lo:lo+32768],side):
                for i,w in enumerate(k.WIDTHS):
                    cut=data[:,15]<=w
                    counts[i,:2]+=[np.count_nonzero(cut),np.count_nonzero(cut&valid)]
                data=data[valid]
                if not len(data):
                    continue
                ok,need,gap=walking(data[:,:13])
                data[:,15]=np.maximum(data[:,15],need)
                data[:,19]=np.minimum(data[:,19],gap)
                for i,w in enumerate(k.WIDTHS):
                    counts[i,2]+=np.count_nonzero(ok&(data[:,15]<=w))
                result.append(data[ok&(data[:,15]<=60)])
    return (np.concatenate(result) if result else np.empty((0,22))),counts


def route(row, steps=1001):
    """Sample a reversible common-branch joint-space path with both wheels installed."""
    params=row[:13]
    t=np.linspace(0,1,steps)
    blend=t*t*(3-2*t)
    gamma=params[2:4]+blend[:,None]*(row[13:15]-params[2:4])
    pitch=blend*params[9]
    q=np.broadcast_to(params,(steps,13))
    pose,ok=k.forward(q[:,:10],gamma)
    ev=evaluate(q,pose,pitch)
    contacts=np.column_stack(tuple(ev[key]<1e-7 for key in ('foot_gap','wheel_gap','caster_gap')))
    ev.update(valid=bool(ok.all() and ev['min_clear'].min()>=-1e-7 and ev['transmission'].min()>1 and
                         contacts[0,0] and contacts[-1,1:].all() and ev['foot_gap'][-1]>=20-1e-7),
              pose=pose, contacts=contacts,gamma=gamma,pitch=pitch,t=t)
    return ev


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power',type=int,default=20)
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True,parents=True)
    unit=qmc.Sobol(12,scramble=True,seed=519).random_base2(args.power)
    result,counts=screen(qmc.scale(unit,BOUNDS[:,0],BOUNDS[:,1]))
    np.save(OUT/'全局候选.npy',result)
    summary=dict(samples=len(unit),branches_per_sample=4,bounds=BOUNDS.tolist(),widths=k.WIDTHS,
                 columns=['闭环与接地／载荷筛选','两端投影包络','足式前后100mm'],counts=counts.tolist(),
                 min_sagittal_margin_mm=STATIC_MARGIN,min_drive_share=MIN_DRIVE_SHARE)
    (OUT/'全局搜索统计.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False)); print('candidates',len(result))


if __name__=='__main__':
    main()
