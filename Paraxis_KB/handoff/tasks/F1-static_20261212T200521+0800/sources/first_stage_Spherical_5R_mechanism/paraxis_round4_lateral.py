"""Anchored 3-D N0372 inverse kinematics, unilateral support and correlated sensitivity."""

from dataclasses import asdict, dataclass, replace
from itertools import product
import json

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc
from scipy.spatial.transform import Rotation

import paraxis_staged_foot as s
import paraxis_staged_paths as p
import search_footwheel as k
from screen_four_angles import kinematics


OUT=s.OUT.parent/'第四轮_横向与弹性联合'
D=p.d
# x,y, roll,pitch,yaw, right and left leg plane twist (rad).
LIMITS=np.array([[-.32,.32],[-.38,.38],[-.57,.57],[-.28,.28],
                 [-.18,.18],[-.75,.75],[-.75,.75]])
SEED=3812


@dataclass(frozen=True)
class Scenario:
    track: float=.40
    foot_track: float=.40
    width: float=.10
    theta: float=5.
    height: float=.80
    mass: float=15.
    balance_y: float=0.
    body_z: float=.075
    foot_yaw: float=0.
    stagger: float=0.
    rise: float=0.
    drive_window: float=40.


def spherical(q):
    out=[]
    for i,(a,b) in enumerate(((60.,50.),(65.,45.))):
        theta=q[...,i,1]
        sg=np.array([-1.,1.])
        c=(-np.cos(np.deg2rad(a))-np.cos(np.deg2rad(b))*np.cos(theta)[...,None]*sg)/(
            np.sin(np.deg2rad(b))*np.sin(theta)[...,None])
        regular=np.max(abs(c),axis=-1)<1.-1e-8
        ref=-np.arccos(-np.cos(np.deg2rad(a))/np.sin(np.deg2rad(b)))
        vals=q[...,i,0,None]-s.m.PHASE[i]-np.arccos(np.clip(c,-1,1))-ref
        out.append((vals,regular))
    return np.stack([x[0] for x in out],axis=-2),out[0][1]&out[1][1]


def anchors(sc):
    return np.array([[sc.stagger/2,-sc.foot_track/2,.05],
                     [-sc.stagger/2,sc.foot_track/2,.05+sc.rise]])


def rotate_points(rot,local):
    return np.einsum('...ij,...klj->...kli',rot,local)


def geometry(x,sc,feet=None):
    """Exactly fix both sole pivots. Each leg retains one twist about O–E."""
    x=np.asarray(x)
    y=x.reshape(-1,7)
    pose=np.column_stack((y[:,:2],np.full(len(y),sc.height)))
    rotations=Rotation.from_euler('xyz',y[:,2:5]*[1.,-1.,1.]).as_matrix()
    hip=np.einsum('nij,kj->nki',rotations,[[0.,-sc.track/2,0.],[0.,sc.track/2,0.]])+pose[:,None]
    feet=anchors(sc) if feet is None else np.broadcast_to(feet,(len(y),2,3))
    target=feet-hip
    dist=np.linalg.norm(target,axis=-1)
    axis=target/np.maximum(dist[...,None],1e-9)
    u=np.array([1.,0.,0.])-axis*axis[...,0,None]
    u/=np.maximum(np.linalg.norm(u,axis=-1,keepdims=True),1e-9)
    v=np.cross(axis,u)
    alpha=y[:,5:,None]
    base=u*np.cos(alpha)+v*np.sin(alpha)
    local,ik=k.inverse(np.broadcast_to(D.row[:10],(len(y)*2,10)),
                        np.column_stack((np.zeros(len(y)*2),-1000*dist.flatten())))
    a=np.stack(local[:2],axis=1).reshape(len(y),2,2,2)/1000
    xyz=a[...,0,None]*base[:,:,None]-a[...,1,None]*axis[:,:,None]
    body=np.einsum('nkli,nij->nklj',xyz,rotations)
    ray=body/np.array(D.lengths[:2])[None,None,:,None]
    q=np.stack((np.arctan2(ray[...,0],-ray[...,2]),np.arccos(np.clip(ray[...,1],-1.,1.))),axis=-1)
    motors,regular=spherical(q)
    local_pts,n,ok=s.m.leg_geometry(D,q)
    pts=rotate_points(rotations,local_pts)+hip[:,:,None]
    norm=np.einsum('nij,nkj->nki',rotations,n)
    w=s.m.wheel_contact(pts[:,:,4],norm,D.radius)
    a=pts[:,:,5]-[0.,0.,D.aux_radius]
    cl,dd,pp,e,wh,au=np.moveaxis(pts,2,0)
    masses=np.array([.52*D.lengths[0],.52*D.lengths[1],.40*D.lengths[2],.48*D.lengths[3],.18,1.,.23])
    total=2*masses.sum()+6.24
    cm_local=np.stack(((hip+cl)/2,(hip+dd)/2,(cl+e)/2,(dd+pp)/2,e,wh,au),axis=2)
    offset=np.array([-.025,0.,-.025])
    cg=((cm_local*masses[None,None,:,None]).sum((1,2))+2*.18*offset+
        3.12*hip.sum(axis=1)+(sc.mass-total)*(pose+rotations@np.array([0.,sc.balance_y,sc.body_z])))/sc.mass
    ankle=np.linalg.norm(e-feet,axis=2).max(axis=1)
    c,dd,pp,e,wheel,aux=np.moveaxis(local_pts,2,0)
    def seg(pt,aa,bb):
        dr=bb-aa
        v=np.clip(np.sum((pt-aa)*dr,axis=-1)/np.maximum(np.sum(dr**2,axis=-1),1e-9),0,1)
        return np.linalg.norm(pt-aa-v[...,None]*dr,axis=-1)
    z=np.zeros_like(c)
    ca=c*.084562/D.lengths[0]
    da=dd*.084562/D.lengths[1]
    clear=np.minimum.reduce((seg(z,c,e)-.060,seg(z,dd,pp)-.060,
        seg(wheel,dd,pp)-D.radius-.007,seg(wheel,ca,c)-D.radius-.007,
        seg(wheel,da,dd)-D.radius-.007,np.linalg.norm(wheel-e,axis=-1)-D.radius-.05,
        np.linalg.norm(wheel-aux,axis=-1)-D.radius-D.aux_radius,
        np.linalg.norm(aux-e,axis=-1)-D.aux_radius-.05,
        seg(aux,dd,pp)-D.aux_radius-.007,seg(aux,da,dd)-D.aux_radius-.007,
        seg(e,dd,pp)-.057)).min(axis=1)
    per=np.linalg.norm(np.cross(c-pp,dd-pp),axis=-1)/np.maximum(
        np.linalg.norm(c-pp,axis=-1)*np.linalg.norm(dd-pp,axis=-1),1e-9)
    reg=ik.reshape(-1,2).all(axis=1)&regular.all(axis=1)&ok.all(axis=1)
    error=np.column_stack((np.deg2rad(sc.theta)-np.max(abs(q[...,1]-np.pi/2),axis=(1,2)),
                           np.deg2rad(sc.drive_window)-np.max(abs(motors),axis=(1,2,3)),
                           np.min(np.c_[w[:,:,2],a[:,:,2]],axis=1),clear,per.min(axis=1)-.012,
                           .0000002-ankle))
    return dict(q=q,N=motors,points=pts,norm=norm,w=w,a=a,com=cg,hip=hip,reg=reg,error=error,pose=y,
                world_R=rotations,angle_sine=per,feet=np.broadcast_to(feet,(len(y),2,3)))


def sole_projection(cg,sc,feet=None):
    pv=anchors(sc)[1] if feet is None else feet[...,1,:]
    ang=np.deg2rad(sc.foot_yaw)
    dx=cg[...,0]-pv[...,0]
    dy=cg[...,1]-pv[...,1]
    local=np.stack((dx*np.cos(ang)+dy*np.sin(ang),-dx*np.sin(ang)+dy*np.cos(ang)),axis=-1)
    return local


def loss(x,sc):
    g=geometry(x,sc)
    py=sole_projection(g['com'][0],sc)
    return float(max(abs(py[0])-.087,abs(py[1])-(sc.width/2-.003)))


def nudge(sc,cloud,multi=3):
    g=geometry(cloud,sc)
    good=g['reg']&(g['error']>=-1e-8).all(axis=1)
    b=np.flatnonzero(good)
    lossvals=np.max(abs(sole_projection(g['com'],sc))-[.087,sc.width/2-.003],axis=1)
    if len(b):
        pick=b[np.argsort(lossvals[b])[:multi]]
        starts=cloud[pick]
        best=(float(lossvals[pick[0]]),cloud[pick[0]],'sobol')
    else:
        label=np.minimum(g['error'],0)
        ids=np.argsort(-label.sum(axis=1)+np.maximum(0,lossvals)*.02)[:multi]
        starts=cloud[ids]
        best=(np.inf,None,'none')
    for i,x in enumerate(starts):
        def rule(x):
            return geometry(x,sc)['error'][0]
        opt=minimize(loss,x,args=(sc,),bounds=LIMITS,method='SLSQP',
                     constraints=[dict(type='ineq',fun=rule)],
                     options=dict(maxiter=65,ftol=5e-9))
        z=geometry(opt.x,sc)
        obj=loss(opt.x,sc)
        if z['reg'][0] and z['error'].min()>=-1.e-7 and obj<best[0]:
            best=(obj,opt.x,'SLSQP')
    return best,g,good,lossvals


def output_row(sc,x,label,gap,good):
    g=geometry(x,sc)
    return dict(**asdict(sc),method=label,geometric_gap_mm=1000*gap,sample_valid=int(good.sum()),
                lateral_gap_mm=1000*(abs(sole_projection(g['com'][0],sc)[1])-(sc.width/2-.003)),
                com_x_mm=1000*g['com'][0,0],com_y_mm=1000*g['com'][0,1],com_z_mm=1000*g['com'][0,2],
                body_roll_deg=np.rad2deg(x[2]),theta_actual_deg=np.max(abs(np.rad2deg(g['q'][0,...,1])-90)),
                drive_angle_max_deg=np.max(abs(np.rad2deg(g['N']))),min_wheel_height_mm=1000*np.min(g['w'][...,2]),
                min_aux_height_mm=1000*np.min(g['a'][...,2]),pose=x.tolist())


def main():
    OUT.mkdir(exist_ok=True,parents=True)
    z=qmc.Sobol(7,scramble=True,seed=SEED).random_base2(13)
    cloud=qmc.scale(z,LIMITS[:,0],LIMITS[:,1])
    cloud=np.vstack(([.04,0,0,0,0,0,0],np.zeros(7),cloud))
    designs=[Scenario()]
    for track,h,theta in product((.20,.25,.30,.35,.40),(.60,.65,.70,.75,.80),(5.,10.,15.,20.)):
        designs.append(Scenario(track,track,.10,theta,h))
    for sc in (Scenario(),Scenario(.25,.25,.14,10,.70),Scenario(.30,.30,.14,15,.70)):
        for w,oy,yg in product((.08,.10,.14,.18),(-.055,0.,.055),(0.,15.)):
            designs.append(replace(sc,width=w,balance_y=oy,foot_yaw=yg))
    designs.extend([replace(Scenario(),foot_track=feet,stagger=st,theta=10) for feet,st in product((.28,.34,.40),(-.08,0.,.08))])
    designs.extend([replace(Scenario(),mass=ma,body_z=zz,rise=rise,theta=10)
                    for ma,zz,rise in product((12.,18.),(-.05,.20),(0.,.03))])
    rows=[]; clouds=[]
    for i,sc in enumerate(dict.fromkeys(designs)):
        (val,x,label),g,ok,lossv=nudge(sc,cloud,4 if i==0 else 2)
        if x is None:
            continue
        rec=output_row(sc,x,label,val,ok)
        rows.append(rec)
        if i%20==0:
            print(i,round(val*1000,2),int(ok.sum()),flush=True)
        ids=np.flatnonzero(ok)[::max(1,int(ok.sum())//240)]
        for j in ids:
            clouds.append(dict(scenario=i,track_mm=1000*sc.track,h_mm=1000*sc.height,theta_deg=sc.theta,
                               X_mm=1000*g['com'][j,0],Y_mm=1000*g['com'][j,1],Z_mm=1000*g['com'][j,2],
                               gap_mm=1000*lossv[j],roll_deg=np.rad2deg(cloud[j,2])))
        if i==0:
            np.savez(OUT/'baseline_cloud.npz',poses=cloud,allowed=ok,com=g['com'],gaps=lossv,
                     q=g['q'],controls=g['N'],constraints=g['error'])
    (OUT/'P0_姿态与敏感性.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),'utf-8')
    s.m.r2.csv_rows(OUT/'P0_最优姿态与参数敏感性.csv',[{k:v for k,v in a.items() if k!='pose'} for a in rows])
    s.m.r2.csv_rows(OUT/'P0_三维质心域.csv',clouds)


if __name__=='__main__':
    main()
