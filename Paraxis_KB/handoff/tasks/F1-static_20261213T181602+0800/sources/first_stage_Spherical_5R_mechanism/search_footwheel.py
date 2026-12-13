"""Paraxis foot/wheel synthesis, fixed-branch geometry and sampled transitions."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import qmc

from screen_planar_stance import cross, intersect_from_origin, norm, polar, segment_radius


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "足轮双构型联合优化"
BASE_ANGLES = np.array([-70.0, 65.0])
B_CAD_ZERO = np.array([47.139785024802194, 11.633210356864959])
WIDTHS = (20, 30, 40, 60)
FOOT_RADIUS = 50.0  # preliminary bounding disk around the foot pivot
MOTOR_RADIUS = 53.0
ARM_START = 84.562433
LINK_RADIUS = 7.0
STANDING_E = np.array([0.0, -750.0])
# OC, OD, standing gamma1/gamma2, CP/CE, R, CW/CE, wheel height, E-up tilt, pitch
BOUNDS = np.array(((150,600),(150,600),(-130,-10),(5,125),(.15,.85),
                   (100,150),(.20,.55),(400,500),(-5,20),(-15,15)), dtype=float)


def rotate(points, degrees):
    c, s = np.cos(np.deg2rad(degrees)), np.sin(np.deg2rad(degrees))
    x, z = np.moveaxis(points, -1, 0)
    return np.stack((c*x - s*z, s*x + c*z), axis=-1)


def azimuth(points):
    return np.rad2deg(np.arctan2(points[..., 0], -points[..., 1]))


def standing(params):
    oc, od, g1, g2, t = params[..., :5].T
    c, d = polar(oc, np.deg2rad(g1)), polar(od, np.deg2rad(g2))
    e = np.broadcast_to(STANDING_E, c.shape)
    p = c + t[..., None]*(e-c)
    return c, d, p, e


def constants(params):
    c, d, p, e = standing(params)
    return (norm(e-c), norm(p-d), np.sign(cross(e,c)), np.sign(cross(p,d)),
            np.sign(cross(d-c,p-c)))


def forward(params, gamma):
    ce, pd, _, _, branch = constants(params)
    oc, od, t = (params[..., i] for i in (0,1,4))
    c, d = polar(oc,np.deg2rad(gamma[...,0])), polar(od,np.deg2rad(gamma[...,1]))
    q, ok = intersect_from_origin(d-c,t*ce,pd,branch)
    p = c+q
    e = c+q/t[...,None]
    return (c,d,p,e),ok


def inverse(params, e):
    ce, pd, c_side, d_side, p_side = constants(params)
    oc, od, t = (params[..., i] for i in (0,1,4))
    c, c_ok = intersect_from_origin(e,oc,ce,c_side)
    p = c+t[...,None]*(e-c)
    d, d_ok = intersect_from_origin(p,od,pd,d_side)
    return (c,d,p,e), c_ok & d_ok & (cross(d-c,p-c)*p_side>1e-8)


def seg_distance(a,b,c,d):
    endpoints = np.minimum.reduce((segment_radius(c-a,d-a),segment_radius(c-b,d-b),
                                   segment_radius(a-c,b-c),segment_radius(a-d,b-d)))
    crosses = ((cross(b-a,c-a)*cross(b-a,d-a)<0) &
               (cross(d-c,a-c)*cross(d-c,b-c)<0))
    return np.where(crosses,0,endpoints)


def evaluate(params, pose, pitch, check_dp_wheel=True):
    """Ground contacts and projected clearance margins (all lengths in mm)."""
    c,d,p,e = pose
    oc,od,r,s = (params[...,i] for i in (0,1,5,6))
    w = c+s[...,None]*(e-c)
    wc,wd,wp,we,ww = (rotate(v,pitch) for v in (c,d,p,e,w))
    foot_height = FOOT_RADIUS-we[...,1]
    wheel_height = r-ww[...,1]
    height = np.maximum(foot_height,wheel_height)
    ca,da=c*(ARM_START/oc)[...,None],d*(ARM_START/od)[...,None]
    # CPE carries the wheel, so their projection overlap represents the intended mounting.
    clearance = [segment_radius(c,e)-MOTOR_RADIUS-LINK_RADIUS,
                 segment_radius(d,p)-MOTOR_RADIUS-LINK_RADIUS,
                 norm(w)-MOTOR_RADIUS-r, norm(e-w)-r-FOOT_RADIUS,
                 segment_radius(ca-w,c-w)-r-LINK_RADIUS,
                 segment_radius(da-w,d-w)-r-LINK_RADIUS,
                 seg_distance(ca,c,d,p)-2*LINK_RADIUS,
                 seg_distance(da,d,c,e)-2*LINK_RADIUS,
                 segment_radius(d-e,p-e)-FOOT_RADIUS-LINK_RADIUS,
                 np.minimum.reduce((wc[...,1],wd[...,1],wp[...,1]))+height-LINK_RADIUS]
    dp_wheel = segment_radius(d-w,p-w)-r-LINK_RADIUS
    if check_dp_wheel:
        clearance.append(dp_wheel)
    cp,pd = c-p,d-p
    transmission = np.rad2deg(np.arcsin(np.clip(abs(cross(cp,pd))/np.maximum(norm(cp)*norm(pd),1e-9),0,1)))
    return dict(H=height, foot_gap=height-foot_height, wheel_gap=height-wheel_height,
                min_clear=np.minimum.reduce(clearance), dp_wheel_clear=dp_wheel, transmission=transmission,
                world=(wc,wd,wp,we,ww))


def arm_margin(gamma):
    return np.abs((gamma-BASE_ANGLES+180)%360-180).max(axis=-1)


def wheel_endpoints(params, heading):
    """Enforce the wheel's height and OC analytically, testing both horizontal roots."""
    oc,od,_,_,t,r,s,h,tilt,pitch = params.T
    ce,pd,_,d_side,p_side = constants(params)
    u = np.stack((heading*np.cos(np.deg2rad(tilt)), np.sin(np.deg2rad(tilt))),axis=-1)
    cz = r-h-s*ce*u[:,1]
    deficit=oc**2-cz**2
    for root in (-1,1):
        c_world=np.stack((root*np.sqrt(np.maximum(0,deficit)),cz),axis=-1)
        w_world=c_world+(s*ce)[:,None]*u
        test=(deficit>0)&(abs(w_world[:,0])<=75)&(r+(1-s)*ce*u[:,1]-FOOT_RADIUS>=20)
        ids=np.flatnonzero(test)
        q=params[ids]
        if not len(ids):
            continue
        c=rotate(c_world[ids],-pitch[ids])
        e=c+rotate(ce[ids,None]*u[ids],-pitch[ids])
        p=c+t[ids,None]*(e-c)
        d,ok=intersect_from_origin(p,od[ids],pd[ids],d_side[ids])
        gamma=np.stack((azimuth(c),azimuth(d)),axis=-1)
        need=np.maximum(arm_margin(gamma),arm_margin(q[:,2:4]))
        keep=(ok & (cross(d-c,p-c)*p_side[ids]>1e-8) & (need<=60))
        q,pose,gamma,need = q[keep], tuple(v[keep] for v in (c,d,p,e)),gamma[keep],need[keep]
        if not len(q):
            continue
        stand_test=evaluate(q,standing(q),0,False)
        wheel_test=evaluate(q,pose,q[:,9],False)
        basic=(stand_test['min_clear']>=0)&(stand_test['wheel_gap']>0)&(stand_test['transmission']>1)
        basic &= (wheel_test['min_clear']>=0)&(wheel_test['foot_gap']>=20-1e-8)&(wheel_test['transmission']>1)
        box=np.column_stack((q,gamma,need,wheel_test['world'][-1][:,0],wheel_test['foot_gap'],
                             np.minimum(stand_test['min_clear'],wheel_test['min_clear']),
                             np.minimum(stand_test['dp_wheel_clear'],wheel_test['dp_wheel_clear']),
                             wheel_test['transmission']))
        yield box,basic


def walking(params):
    """The two 100 mm foot paths are evaluated with the wheel already mounted."""
    need=np.zeros(len(params)); min_clear=np.full(len(params),np.inf)
    min_dp=min_clear.copy(); min_phi=min_clear.copy(); pass_walk=np.ones(len(params),dtype=bool)
    for x in np.linspace(-100,100,21):
        e=np.broadcast_to([x,-750],(len(params),2))
        pose,ok=inverse(params,e)
        phase=np.stack(tuple(azimuth(v) for v in pose[:2]),axis=-1)
        ev=evaluate(params,pose,0,False)
        pass_walk &= ok&(ev['min_clear']>=0)&(ev['wheel_gap']>0)&(ev['transmission']>1)
        need=np.maximum(need,arm_margin(phase)); min_clear=np.minimum(min_clear,ev['min_clear'])
        min_dp=np.minimum(min_dp,ev['dp_wheel_clear']); min_phi=np.minimum(min_phi,ev['transmission'])
    return pass_walk,need,min_clear,min_dp,min_phi


def screen_samples(designs):
    result=[]; counts=np.zeros((4,5),int)
    for start in range(0,len(designs),32768):
        for heading in (1,-1):
            for block,basic in wheel_endpoints(designs[start:start+32768],heading):
                for i,w in enumerate(WIDTHS):
                    counts[i,0:3]+=[np.count_nonzero(block[:,12]<=w),np.count_nonzero((block[:,12]<=w)&basic),
                                    np.count_nonzero((block[:,12]<=w)&basic&(block[:,16]>=0))]
                block=block[basic]
                if not len(block):
                    continue
                ok,need,clear,dp_clear,phi=walking(block[:,:10])
                block[:,12]=np.maximum(block[:,12],need)
                block[:,15]=np.minimum(block[:,15],clear)
                block[:,16]=np.minimum(block[:,16],dp_clear)
                for i,w in enumerate(WIDTHS):
                    counts[i,3:]+= [np.count_nonzero(ok&(block[:,12]<=w)),
                                     np.count_nonzero(ok&(block[:,12]<=w)&(block[:,16]>=0))]
                result.append(block[ok&(block[:,12]<=60)])
    data=np.concatenate(result) if result else np.empty((0,18))
    return data,counts


def route(params, end_gamma, steps=181, waypoints=None, strict=True):
    start=np.r_[params[2:4],0.]
    end=np.r_[end_gamma,params[9]]
    knots=np.stack([start, *(waypoints or []), end])
    seq=[]
    for a,b in zip(knots[:-1],knots[1:]):
        t=np.linspace(0,1,steps//(len(knots)-1)+1)[:,None]
        t=t*t*(3-2*t)
        seq.extend(a+(b-a)*t[:-1])
    seq=np.array([*seq,end]); gamma,pitch=seq[:,:2],seq[:,2]
    p=np.broadcast_to(params,(len(seq),10))
    pose,ok=forward(p,gamma)
    ev=evaluate(p,pose,pitch,strict)
    contacts=ev['wheel_gap']<1e-8
    support_changes=np.count_nonzero(contacts[1:]!=contacts[:-1])
    ev.update(valid=bool(ok.all() and ev['min_clear'].min()>=-1e-7 and ev['transmission'].min()>1 and
                         not contacts[0] and contacts[-1] and support_changes==1),
              contacts=contacts,gamma=gamma,pitch=pitch,pose=pose,branch_ok=bool(ok.all()))
    return ev


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--power',type=int,default=19)
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True)
    designs=qmc.Sobol(10,scramble=True,seed=436).random_base2(args.power)
    data,counts=screen_samples(qmc.scale(designs,BOUNDS[:,0],BOUNDS[:,1]))
    np.save(OUT/'全局候选.npy',data)
    result={'sobol_design_count':2**args.power,'heading_and_root_count':4,
            'counts':counts.tolist(),'widths':WIDTHS,'bounds':BOUNDS.tolist(),
            'column_names':['闭环两端及限角','两端主要包络','两端含 DP 与轮投影','足式 ±100 mm','足式 ±100 mm 含 DP 与轮投影']}
    (OUT/'全局搜索统计.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False)); print('candidate rows',len(data))


if __name__=='__main__':
    main()
