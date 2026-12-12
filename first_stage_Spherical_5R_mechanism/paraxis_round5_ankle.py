"""Roll stiffness inverse problem with anchored feet and load continuity."""

from dataclasses import replace

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, coo_matrix, hstack, vstack
from scipy.spatial.transform import Rotation

import paraxis_round5_loads as model


def frame(degrees_x):
    g=model.lateral.geometry(degrees_x,model.SC)
    s=model.support.static_state(g,model.SC)
    x=s['xyz'][:,3]-s['xyz'][:,0]
    x/=np.linalg.norm(x,axis=1)[:,None]
    y=-g['norm'][0]
    R=np.stack((x,y,np.cross(x,y)),axis=-1)
    a=Rotation.from_matrix(R).as_euler('XYZ')
    pitch_axis=Rotation.from_euler('x',a[:,0]).apply([0.,1.,0.])
    return s,a,pitch_axis


def system(states, mode, neutral, supplied_k=None, cap='Short', zero_pitch_ref=None,
           max_roll_bias=2.,maximize_stiffness=False):
    packed=[]
    for i,(s,a,axis) in enumerate(states):
        d=model.support.support(s,model.SC,level=cap,normal=(0.,None) if i==len(states)-1 else (None,None),
                                mu=.50,want=None,matrix=True)
        packed.append(d)
    ids=np.r_[0,np.cumsum([len(x['bounds']) for x in packed])]
    n=ids[-1]
    A=block_diag([x['eq'] for x in packed],format='csr')
    B=block_diag([x['ub'] for x in packed],format='csr')
    # Last three variables are constant shared roll stiffness and left/right
    # bias torque at the selected installed zero. Roll axes start along foot X.
    eq=hstack((A,coo_matrix((A.shape[0],3))),format='csr')
    ub=hstack((B,coo_matrix((B.shape[0],3))),format='csr')
    e=np.concatenate([x['b'] for x in packed])
    u=np.concatenate([x['u'] for x in packed])
    add=[]; data=[]; bounds=[]
    def constraint(target, value, region, vals, k=0., bias=None):
        number=len(target)
        col=np.flatnonzero(vals)
        data.extend((number,region+int(j),vals[j]) for j in col)
        if k:
            data.append((number,n,k))
        if bias is not None:
            data.append((number,n+bias+1,1.))
        target.append(value)
    for i,(s,a,axis) in enumerate(states):
        r=packed[i]
        for leg in range(2):
            # On the level, symmetric foot with centred lateral COM, gravity
            # produces no Roll moment. The mirrored sign is carried by rho.
            constraint(add,0.,ids[i],r['ankle'][leg,0],a[leg,0]-neutral[leg],
                       leg if mode=='adjust_preload' else None)
            if zero_pitch_ref is not None:
                law=zero_pitch_ref
                foot_weight=np.cross([-.025,0.,-.025],[0.,0.,-.18*model.G])
                desired=-law.stiffness*(a[leg,1]-law.rest)-axis[leg]@foot_weight
                constraint(add,desired,ids[i],axis[leg]@r['ankle'][leg])
    rr,cc,vv=zip(*data)
    eq=vstack((eq,coo_matrix((vv,(rr,cc)),shape=(len(add),n+3))),format='csr')
    e=np.r_[e,add]
    rr,cc,vv=[],[],[]
    for i in range(len(states)-1):
        p=packed[i]['force'].reshape(18,-1)
        q=packed[i+1]['force'].reshape(18,-1)
        for j in range(18):
            if not (p[j].any() or q[j].any()):
                continue
            for sign in (-1,1):
                row=len(bounds)
                bounds.append(2.5)
                for P,t,k in ((p,i,sign),(q,i+1,-sign)):
                    columns=np.flatnonzero(P[j])
                    rr.extend([row]*len(columns))
                    cc.extend((ids[t]+columns).tolist())
                    vv.extend((k*P[j,columns]).tolist())
    ub=vstack((ub,coo_matrix((vv,(rr,cc)),shape=(len(bounds),n+3))),format='csr')
    u=np.r_[u,bounds]
    c=np.zeros(n+3)
    if supplied_k is None:
        c[n]=-1. if maximize_stiffness else 1.
    else:
        c[ids[1:]-1]=1.
    stiffness=(0.,500.) if supplied_k is None else (supplied_k,supplied_k)
    preload=(-max_roll_bias,max_roll_bias) if mode=='adjust_preload' else (0.,0.)
    sol=linprog(c,A_eq=eq,b_eq=e,A_ub=ub,b_ub=u,
                bounds=[y for x in packed for y in x['bounds']]+[stiffness,preload,preload],method='highs')
    if not sol.success:
        return dict(status='no_solution',solver=sol.message),None
    peaks=[]
    for i,k in enumerate(packed):
        x=sol.x[ids[i]:ids[i+1]]
        peaks.append(float(abs(k['m_motor']@x+k['g_motor']).max()))
    return dict(status='pass',k_Nm_rad=sol.x[n],bias_Nm=sol.x[-2:],peak_motor_Nm=max(peaks)),sol.x[n]


def main():
    a,b,c=model.poses()
    cfg={'24Nm':b,'22Nm':c}
    report={}
    angles=[]
    ce=model.paths.config(397)[0]
    for label,x in cfg.items():
        states=[frame(a+(x-a)*z) for z in np.linspace(0,1,161)]
        angle=np.stack([s[1] for s in states])
        ref=angle[0,:,0]
        required=np.cross(states[-1][0]['cg']-states[-1][0]['feet'][1],[0.,0.,model.SC.mass*model.G])
        beta=angle[-1,1,0]-ref[1]
        endpoint_k= -required[0]/beta if abs(beta)>1.e-10 else None
        values={}
        for cap in ('Short','C'):
            for kind,pitch in (('ideal_pitch',None),('CE_pitch',ce)):
                for mode in ('no_preload','adjust_preload'):
                    row,_=system(states,mode,ref,cap=cap,zero_pitch_ref=pitch)
                    values[f'{cap}_{kind}_{mode}']=row
        part,_=system(states,'adjust_preload',ref,cap='Short',maximize_stiffness=True)
        values['Short_ideal_pitch_adjust_preload_max_k']=part
        for i,r in enumerate(angle):
            angles.append(dict(case=label,sample=i,s=i/160.,
                **{f'{leg}_{k}_deg':np.rad2deg(r[j,k0]) for j,leg in enumerate('LR')
                   for k0,k in enumerate(('roll','pitch','yaw_residual'))}))
        report[label]=dict(left_right_roll_range_deg=np.rad2deg(np.array([angle[...,0].min(axis=0),
                           angle[...,0].max(axis=0)]).T),max_abs_yaw_residual_deg=np.max(abs(np.rad2deg(angle[...,2])),axis=0),
                           final_contact_world_moment_Nm=required,
                           neutral_unpreloaded_endpoint_k_Nm_rad=endpoint_k,
                           endpoint_roll_relative_deg=np.rad2deg(beta),
                           neutral_basis='standing roll angle per side; roll axis foot world X; pitch axis carried by roll frame',
                           trials=values)
        print(label,report[label],flush=True)
    model.write_json('Roll刚度反求与空间约束.json',report)
    model.write_csv('Roll_Pitch_偏航残差逐帧.csv',angles)


if __name__=='__main__':
    main()
