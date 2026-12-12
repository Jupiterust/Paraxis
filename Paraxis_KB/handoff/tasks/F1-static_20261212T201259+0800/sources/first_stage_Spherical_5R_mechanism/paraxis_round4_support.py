"""Stage A/B/C/D, anchored Jacobian and supported onset paths."""

from dataclasses import asdict, replace
from itertools import product
import json

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog, minimize
from scipy.stats import qmc
from scipy.spatial.transform import Rotation

import paraxis_round4_lateral as l
import paraxis_staged_foot as s
import paraxis_staged_paths as p


def static_state(gg,sc):
    q=gg['q'][0]
    R=gg['world_R'][0]
    hip=gg['hip'][0]
    xyz=gg['points'][0]
    lam,inv=s.m.spherical(q,l.D)
    J=np.empty((2,6,3,4))
    AA=np.empty((2,3,4))
    stp=1e-6
    for i in range(4):
        now=q.copy(); prev=q.copy()
        now[:,i//2,i%2]+=stp
        prev[:,i//2,i%2]-=stp
        ps,an,_=s.m.leg_geometry(l.D,now)
        ms,nn,_=s.m.leg_geometry(l.D,prev)
        J[...,i]=(ps-ms)@R.T/(2*stp)
        dn=(an-nn)@R.T/(2*stp)
        X=(xyz[:,3]-xyz[:,0])/l.D.lengths[2]
        Y=-gg['norm'][0]
        Z=np.cross(X,Y)
        a=(J[:,3,:,i]-J[:,0,:,i])/l.D.lengths[2]
        b=-dn
        c=np.cross(a,Y)+np.cross(X,b)
        AA[...,i]=.5*(np.cross(X,a)+np.cross(Y,b)+np.cross(Z,c))
    de=np.zeros((2,4,4))
    de[:,:2,:2]=np.linalg.inv(np.swapaxes(inv[:,0],-1,-2))
    de[:,2:,2:]=np.linalg.inv(np.swapaxes(inv[:,1],-1,-2))
    ma=.52*l.D.lengths[0]; mb=.52*l.D.lengths[1]; mc=.4*l.D.lengths[2]; md=.48*l.D.lengths[3]
    # J for each distributed mass with respect to each leg generalized coordinate.
    massW=ma*J[:,0]/2+mb*J[:,1]/2+mc*(J[:,0]+J[:,3])/2+md*(J[:,1]+J[:,2])/2+.18*J[:,3]+J[:,4]+.23*J[:,5]
    grav=np.einsum('nij,nj->ni',de,-s.m.G*massW[:,2])
    fb=xyz[:,3]-xyz[:,0]
    th=np.arctan2(fb[:,2],fb[:,0])
    return dict(q=q,J=J,AA=AA,dec=de,gravity=grav,massJ=massW,angle=th,hip=hip,
                gg=gg,phase=lam.flatten(),feet=gg['feet'][0],cg=gg['com'][0],xyz=xyz)


def support(state,sc,loads=None,level='C',normal=(None,None),mu=.55,edge=.003,caps=None,sole_angle=(0.,0.),
            stiffness=None, want=(1,0,-1), rolling=False,previous=None,step=8.,matrix=False):
    """General support polytope. D adds pitch spring and explicit ankle-axis test."""
    g=state['gg']
    wp=g['w'][0]; ap=g['a'][0]
    ef=state['feet']; xyz=state['xyz']; cg=state['cg']
    if loads is None:
        loads=('E','E')
    wb=sc.width
    mg=sc.mass*s.m.G
    axes=g['norm'][0]
    pts=[]
    gravity=state['gravity'].copy()
    springs=np.zeros(2)
    if level=='D':
        e,_,cx=p.config(397)
        if stiffness is not None:
            e=replace(e,stiffness=stiffness)
        springs=e.stiffness*(-state['angle']-e.rest)
        # The candidate pitch hinge has no independent roll/yaw leveling.
        # Require the real hinge axis to agree with the anchored sole.
        foot_axis=Rotation.from_euler('z',sc.foot_yaw,degrees=True).as_matrix()[:,1]
        for leg,mode in enumerate(loads):
            if 'E' in mode and abs(np.dot(foot_axis,axes[leg]))<np.cos(np.deg2rad(.05)):
                return None
        gravity+=np.einsum('nij,nj->ni',state['dec'], -springs[:,None]*state['AA'][:,1,:])
    for i,mode in enumerate(loads):
        if 'E' in mode:
            pos=ef[i]
            R=Rotation.from_euler('zy',[np.deg2rad(sc.foot_yaw),-sole_angle[i]]).as_matrix()
            xx=(-.09+edge,.09-edge) if abs(sole_angle[i])<1.e-6 else ((-.09,) if sole_angle[i]>0 else (.09,))
            for x,y in product(xx,(-wb/2.+edge,wb/2.-edge)):
                offs=R@np.array([x,y,-.05])
                angular=state['AA'][i].copy()
                if level=='D':
                    angular[1]=0.
                jf=state['J'][i,3]+np.cross(angular.T,offs).T
                pts.append((i,0,pos+offs,jf,offs))
        if 'W' in mode:
            pts.append((i,1,wp[i],state['J'][i,4],wp[i]-xyz[i,4]))
        if 'A' in mode:
            pts.append((i,2,ap[i],state['J'][i,5],ap[i]-xyz[i,5]))
    cols=3*len(pts)+1
    B=np.zeros((6,cols)); T=np.zeros((8,cols)); an=np.zeros((2,3,cols)); N=np.zeros((2,3,cols))
    ub=[]; br=[]; bd=[]; Frows=np.zeros((2,3,3,cols)); drive=[]
    for j,(i,t,z,J,offs) in enumerate(pts):
        idx=slice(3*j,3*j+3)
        B[:3,idx]=np.eye(3)
        B[3:,idx]=np.cross(z-cg,np.eye(3)).T
        T[4*i:4*i+4,idx]=state['dec'][i]@J.T
        N[i,t,3*j+2]=1.
        Frows[i,t,:,idx]=np.eye(3)
        bd.extend(([(0.,0.)]*2 if t==2 else [(None,None)]*2)+[(0.,None)])
        for ag in np.arange(8)*np.pi/4:
            t0=np.zeros(cols)
            t0[idx]=[np.cos(ag),np.sin(ag),-mu*np.cos(np.pi/8)]
            ub.append(t0); br.append(0.)
        if t==0:
            an[i,:,idx]=np.cross(offs,np.eye(3)).T
        if t==1:
            wc=np.zeros(cols)
            wc[idx]=axes[i]@np.cross(offs,np.eye(3)).T
            drive.append(wc)
    b=[0.,0.,mg,0.,0.,0.]
    for i,v in enumerate(normal):
        if v is not None:
            B=np.vstack((B,N[i,0]))
            b.append(v)
    for i,mode in enumerate(loads):
        if level=='D' and 'E' in mode:
            B=np.vstack((B,an[i,1]))
            b.append(-springs[i]+.18*s.m.G*.025)
    c=np.zeros(cols); c[-1]=1.
    for sg in (-1.,1.):
        for u,tau in zip(T,gravity.flatten()):
            ub.append(sg*u-c); br.append(-sg*tau)
        for r in drive:
            ub.append(sg*r); br.append(4.)
        if caps is not None:
            for k in range(2):
                for j,cap in enumerate(caps):
                    ub.append(sg*an[k,j]); br.append(cap)
    if previous is not None:
        for i,vs in enumerate(previous):
            for t,value in enumerate(vs):
                r=N[i,t]
                ub.extend((r,-r)); br.extend((value+step,step-value))
    cap=np.inf if level=='B' else 11.16 if level in ('C','D') else 30.47
    bd.append((0.,cap))
    if want is not None:
        c=-want[2]*N[want[0],want[1]]
    if matrix:
        return dict(eq=B,b=np.array(b),ub=np.asarray(ub),u=np.array(br),bounds=bd,force=Frows,
                    cop=None,m_motor=T,g_motor=gravity.flatten(),ankle=an)
    res=linprog(c,A_ub=ub,b_ub=br,A_eq=B,b_eq=b,bounds=bd,method='highs')
    if not res.success:
        return None
    forces=np.einsum('abcd,d->abc',Frows,res.x)
    return dict(forces=forces,torque=-(T@res.x+gravity.flatten()),
                ankle=np.einsum('abc,c->ab',an,res.x),loads=forces[...,2],
                geom=g)


def projected_path(sc,xx):
    start=np.array([.038,0.,0.,0.,0.,0.,0.])
    intermediate=(xx+start)*.5
    y=np.linspace(0,1,111)
    path=(1-y[:,None])*start+y[:,None]*xx
    exact=l.geometry(path,sc)
    valid=exact['reg']&(exact['error']>=-1.e-7).all(axis=1)
    return path,exact,valid


def independent_layer(sc,x,polish=True):
    """The normal-force-limited tests span all the statement's constraint levels."""
    g=l.geometry(x,sc)
    st=static_state(g,sc)
    rec={}
    for level in ('B','C','Short','D'):
        d=support(st,sc,level=level,normal=(0.,None),want=None)
        rec[level]=None if not d else dict(peak_Nm=float(abs(d['torque']).max()),shoe_Nm=d['ankle'].tolist(),
                                          motors_Nm=d['torque'].tolist())
    rec['axis_mismatch_deg']=np.rad2deg(np.arccos(np.clip(abs(g['norm'][0,:,1]),0.,1.))).tolist()
    rec['required_ankle_Nm']=np.cross(st['cg']-st['feet'][1],[0.,0.,sc.mass*s.m.G]).tolist()
    return rec


def strict_geometry(sc,cloud):
    # With both soles anchored yaw=0 and a single-pitch ankle, vertical leg
    # planes are fixed at the sole's y planes. Solve from those equalities.
    width=sc.foot_track
    rolls=np.deg2rad(np.linspace(-25,25,351))
    cos_vals=np.cos(rolls)
    mismatch=float(np.min(abs(sc.track*cos_vals-width)))
    x=np.array([.038,0.,0.,0.,0.,0.,0.])
    g=l.geometry(x,sc)
    y=g['com'][0,1]
    # No free lateral body shift through a vertical plane while both y anchors are fixed.
    return dict(pelvis_y_mm=0.,geometric_lateral_gap_mm=1000*(width/2-sc.width/2+.003-y),
                min_hip_track_residual_mm=1000*mismatch,requirements='n_L=n_R=sole lateral axis')


def jacobian_at(sc,x):
    st=static_state(l.geometry(x,sc),sc)
    g=st['gg']
    # General rates u = [body xyz, spatial rotation xyz, 8 motor angles].
    A=np.zeros((6,14))
    C=np.zeros((3,14))
    com=st['cg']; body=np.r_[x[:2],sc.height]
    C[:,:3]=np.eye(3); C[:,3:6]=np.cross(np.eye(3),com-body).T
    for i in range(2):
        f=st['feet'][i]
        inv=st['dec'][i].T
        rows=slice(i*3,i*3+3); motors=slice(6+4*i,10+4*i)
        A[rows,:3]=np.eye(3)
        A[rows,3:6]=np.cross(np.eye(3),f-body).T
        A[rows,motors]=st['J'][i,3]@inv
        C[:,motors]=st['massJ'][i]@inv/sc.mass
    Y=null_space(A)
    # Fix height and restrict yaw/pitch for an interpretable lateral comparison.
    locked=np.eye(14)[[2,4,5]]
    H=np.vstack((A,locked))
    Q=null_space(H)
    # Express the minimum motor-norm solution that moves the COM at 1 m/s.
    pinv=np.linalg.pinv(Q[6:])
    cm=C@Q@pinv
    rank=np.linalg.matrix_rank(C@Q)
    out=dict(C=C.tolist(),A=A.tolist(),constraint_rank=int(np.linalg.matrix_rank(A)),
             nullity=int(Y.shape[1]),pinned_rank=int(rank),
             full_projected_singular=np.linalg.svd(C@Y,compute_uv=False).tolist(),
             fixed_H_pitch_yaw_singular=np.linalg.svd(cm,compute_uv=False).tolist(),
             fixed_H_pitch_yaw_com_lateral_m_per_rad=float(np.linalg.norm(cm[1])),
             required_motor_norm_rad_s_at_50mm_s=float(.05/np.linalg.norm(cm[1])))
    return out


def layer_replay(rows):
    configs=[l.Scenario(),l.Scenario(.20,.20,.18,5.,.80),l.Scenario(.30,.30,.14,10.,.70),
             l.Scenario(.40,.40,.10,20.,.65)]
    result={}
    for i,sc in enumerate(configs):
        selected=min(rows,key=lambda r:sum(abs(r.get(k,v)-v) for k,v in asdict(sc).items()))
        ref=np.array(selected['pose'])
        path,g,mask=projected_path(sc,ref)
        snapshots=[]
        for k,(x,good) in enumerate(zip(path,mask)):
            geom=l.geometry(x,sc)
            record=dict(index=k,kinematic_valid=bool(good),comX_mm=1000*geom['com'][0,0],
                        comY_mm=1000*geom['com'][0,1],comZ_mm=1000*geom['com'][0,2],
                        roll_deg=np.rad2deg(x[2]),body_x_mm=1000*x[0],body_y_mm=1000*x[1],
                        height_mm=1000*sc.height,geometric_gap_mm=1000*l.loss(x,sc))
            for mode in ('B','C','Short','D'):
                a=support(static_state(geom,sc),sc,level=mode) if good else None
                record[mode+'_leftFoot_N']=float(a['loads'][0,0]) if a else None
                if mode=='C':
                    for j in range(8):
                        record[f'M{j+1}_Nm']=a['torque'][j] if a else None
            snapshots.append(record)
        l.s.m.r2.csv_rows(l.OUT/f'横向_{i}_加密错步准备.csv',snapshots)
        result[str(i)]=dict(scenario=asdict(sc),endpoint=independent_layer(sc,ref),
                             strict=strict_geometry(sc,path),jacobian=jacobian_at(sc,ref),
                             joint_standing=jacobian_at(sc,np.array([.038,0,0,0,0,0,0.])),
                             min_normal={j:min((x[j+'_leftFoot_N'] for x in snapshots if x[j+'_leftFoot_N'] is not None),
                                              default=None) for j in ('B','C','Short','D')},
                             trace_frames=len(snapshots),geometry_pass=int(mask.sum()),
                             axis_mismatch_waist_deg=np.rad2deg(np.arccos(np.clip(abs(g['norm'][...,1]),0.,1.))).tolist())
    return result


if __name__=='__main__':
    rows=json.loads((l.OUT/'P0_姿态与敏感性.json').read_text('utf-8'))
    records=layer_replay(rows)
    (l.OUT/'A到D分级与雅可比.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),'utf-8')
    for j,v in records.items():
        print(j,v['min_normal'],v['endpoint'],flush=True)
