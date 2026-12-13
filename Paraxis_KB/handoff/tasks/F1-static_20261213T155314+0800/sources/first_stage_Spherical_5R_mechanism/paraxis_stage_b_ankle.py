"""Offset ankle closure, passive moment constraints and local anchored replanning."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation

import paraxis_round4_joint as joint
import paraxis_round4_lateral as lat
import paraxis_round4_support as supp
import paraxis_round5_loads as old
import paraxis_stage_b_geometry as geom
from paraxis_stage_b_interface import table,write


@dataclass(frozen=True)
class Ankle:
    name: str
    order: str='XYZ'
    offset_m: float=0.
    single_pitch: bool=False
    k_roll: float=0.
    k_yaw: float | None=None
    yaw_range_deg: float=.05
    roll_range_deg: float=30.
    pitch_elastic: bool=True
    axis_yaw_deg: float=0.


OPTIONS=(Ankle('single_pitch',single_pitch=True),Ankle('coincident_pitch_roll_free'),
         Ankle('coincident_pitch_roll_elastic',k_roll=9.),Ankle('offset14_pitch_roll_free',offset_m=.014),
         Ankle('offset14_pitch_roll_elastic',offset_m=.014,k_roll=9.),
         Ankle('offset14_pitch_first_elastic',order='YXZ',offset_m=.014,k_roll=9.),
         Ankle('offset14_finite_yaw',offset_m=.014,k_roll=9.,k_yaw=8.,yaw_range_deg=15.),
         Ankle('offset14_axes_rotated_left_plus10_right_minus10',offset_m=.014,k_roll=9.,axis_yaw_deg=10.),
         Ankle('offset14_axes_rotated_left_minus10_right_plus10',offset_m=.014,k_roll=9.,axis_yaw_deg=-10.),
         Ankle('ideal_level',pitch_elastic=False))
FOOT_CG=np.array([-.025,0.,-.025])
WEIGHT=np.array([0.,0.,-.18*9.81])
SPRING=old.paths.config(397)[0]
STANCE=old.poses()[0]
SC=old.SC
REST=geom.leg_frame(geom.geometry(geom.BASE,STANCE,SC))
STAND_PITCH=Rotation.from_matrix(REST).as_euler('XYZ')[:,1]
CONTACT_TOL_M=0.00005
ANGLE_TOL=np.deg2rad(.05)


def axes_and_offset(angles,ank):
    """Intrinsic axes are returned with the corresponding origin in the sole frame."""
    Rx=Rotation.from_euler('x',angles[:,0])
    Ry=Rotation.from_euler('y',angles[:,1])
    z=np.broadcast_to([0.,0.,ank.offset_m],(2,3))
    zero=np.zeros_like(z)
    if ank.order=='XYZ':
        offset=z-Rx.apply(z)
        ar=np.broadcast_to([1.,0.,0.],(2,3))
        ap=Rx.apply([0.,1.,0.])
        ay=(Rx*Ry).apply([0.,0.,1.])
        origins=np.stack((z,offset,offset),axis=1)
    else:
        offset=Ry.apply(z-Rx.apply(z))
        ar=Ry.apply([1.,0.,0.])
        ap=np.broadcast_to([0.,1.,0.],(2,3))
        ay=(Ry*Rx).apply([0.,0.,1.])
        origins=np.stack((Ry.apply(z),zero,offset),axis=1)
    return np.stack((ar,ap,ay),axis=1),origins,offset


def decompose(g,ank):
    frame=geom.leg_frame(g)@REST.transpose(0,2,1)
    t=Rotation.from_euler('z',[ank.axis_yaw_deg,-ank.axis_yaw_deg],degrees=True).as_matrix()
    a=Rotation.from_matrix(t.transpose(0,2,1)@frame@t).as_euler(ank.order)
    if ank.order=='YXZ':
        a=a[:,[1,0,2]]
    ax,origin,offset=axes_and_offset(a,ank)
    ax=np.einsum('lij,lkj->lki',t,ax)
    origin=np.einsum('lij,lkj->lki',t,origin)
    offset=np.einsum('lij,lj->li',t,offset)
    if not ank.pitch_elastic:
        return a,ax,origin,offset,np.zeros((2,2))
    roll=np.maximum(0.,abs(a[:,0])-np.deg2rad(ank.roll_range_deg if not ank.single_pitch else .05))
    yaw=np.maximum(0.,abs(a[:,2])-np.deg2rad(ank.yaw_range_deg))
    return a,ax,origin,offset,np.stack((roll,yaw),axis=1)


def moved(x,ank,offset_geometry):
    f0=lat.anchors(SC)
    feet=f0.copy()
    for _ in range(5 if offset_geometry else 1):
        g=geom.geometry(geom.BASE,x,SC,feet)
        a,ax,orig,off,err=decompose(g,ank)
        if offset_geometry:
            feet=f0+off
    delta=g['points'][0,:,3]-(f0+off)
    st=geom.state(geom.BASE,g,SC)
    # The soles stay at the two anchors during this preparation. Geometry
    # had attached their point masses to the displaced mathematical E.
    st['cg']=st['cg']+(.18/SC.mass)*np.sum(f0-g['points'][0,:,3],axis=0)
    return g,st,a,ax,orig,off,err,delta


def passive_axes(ank,j):
    if not ank.pitch_elastic:
        return ()
    i=[1] if ank.single_pitch else [0,1]
    if ank.k_yaw is not None:
        i.append(2)
    return i


def spring_moment(ank,a,ax,j):
    return np.array([-ank.k_roll*a[0],-SPRING.stiffness*(a[1]+STAND_PITCH[j]-SPRING.rest),
                     -(ank.k_yaw or 0.)*a[2]])


def support_frame(result,ank,limit='B',none_left=False,fit_closure=True,edge=.005):
    g,st,a,ax,orig,off,err,delta=result
    if not g['reg'][0] or g['error'].min() < -1.e-7:
        return None,'leg_or_angle'
    if fit_closure and (abs(delta).max()>CONTACT_TOL_M or err.max()>1.e-10):
        return None,'ankle_closure'
    o=lat.anchors(SC)
    proxy=dict(st,feet=o)
    # The four corner forces are applied in the same world frame. The base
    # LP's motor mapping is then corrected for the true reference at leg E.
    model=supp.support(proxy,SC,level=limit,normal=(0.,None) if none_left else (None,None),
                       mu=.50,edge=edge,want=None,matrix=True)
    extra=[]; rhs=[]
    adj=np.zeros_like(model['m_motor'])
    gravity=st['gravity'].flatten().copy()
    for j in range(2):
        force=model['force'][j,0]
        shift=o[j]-st['xyz'][j,3]
        new_contact=st['dec'][j]@st['AA'][j].T@np.cross(shift,np.eye(3)).T@force
        adj[j*4:j*4+4]=new_contact
        # Geometry's distributed mass uses the supplied ankle location. A
        # planted foot's actual CM follows its sole, not the displaced axis.
        if fit_closure and ank.pitch_elastic:
            wt=np.cross(o[j]+FOOT_CG-st['xyz'][j,3],WEIGHT)
            gravity[j*4:j*4+4]+=st['dec'][j]@st['AA'][j].T@wt
        for k in passive_axes(ank,j):
            p=orig[j,k]
            ground_m=model['ankle'][j]-np.cross(p,np.eye(3)).T@force
            foot_m=np.cross(FOOT_CG-p,WEIGHT)
            extra.append(ax[j,k]@ground_m)
            rhs.append(spring_moment(ank,a[j],ax[j],j)[k]-ax[j,k]@foot_m)
    model['g_motor']=gravity
    model['m_motor']+=adj
    old_objective=np.zeros(len(model['bounds']))
    old_objective[-1]=1.
    # The final 16 inequalities in the two-foot base model are motor caps.
    model['ub'][-16:]=np.concatenate((-model['m_motor']-old_objective,model['m_motor']-old_objective))
    model['u'][-16:]=np.r_[gravity,-gravity]
    if extra:
        model['eq']=np.vstack((model['eq'],extra))
        model['b']=np.r_[model['b'],rhs]
    return model,'assembled'


def run_frame(result,ank,level='B',single=False,fit=True,edge=.005):
    m,status=support_frame(result,ank,limit=level,none_left=single,fit_closure=fit,edge=edge)
    if m is None:
        return status,None,None
    c=np.zeros(len(m['bounds']))
    c[-1]=1.
    opt=linprog(c,A_eq=m['eq'],b_eq=m['b'],A_ub=m['ub'],b_ub=m['u'],bounds=m['bounds'],method='highs')
    return 'passed' if opt.success else 'force',opt,m


def required_roll(result,ank,none_left=False):
    """Minimum of maximum Roll holding moments for relaxed geometry and ideal Pitch."""
    g,st,a,axes,origin,off,err,delta=result
    model,status=support_frame(result,OPTIONS[-1],limit='Short',none_left=none_left,fit_closure=False)
    if model is None:
        return None
    d=len(model['bounds'])
    new_rows=[]
    rhs=[]
    for j in range(2):
        A=model['ankle'][j]-np.cross(origin[j,0],np.eye(3)).T@model['force'][j,0]
        gravity=axes[j,0]@np.cross(FOOT_CG-origin[j,0],WEIGHT)
        projection=axes[j,0]@A
        for sign in (-1.,1.):
            new_rows.append(np.r_[sign*projection,-1.])
            rhs.append(-sign*gravity)
    c=np.zeros(d+1)
    c[-1]=1.
    result=linprog(c,A_eq=np.pad(model['eq'],((0,0),(0,1))),b_eq=model['b'],
                   A_ub=np.vstack((np.pad(model['ub'],((0,0),(0,1))),new_rows)),b_ub=np.r_[model['u'],rhs],
                   bounds=model['bounds']+[(0.,None)],method='highs')
    return float(result.fun) if result.success else None


def optimize_end(target,ank):
    @lru_cache(maxsize=8)
    def point(v):
        return moved(np.array(v),ank,True)
    def geom_constraint(v):
        g,st,a,ax,orig,off,err,delta=point(tuple(v))
        out=list(g['error'][0,:5])
        out.extend(np.deg2rad([ank.roll_range_deg if not ank.single_pitch else .05,ank.yaw_range_deg])-abs(a[:,[0,2]]))
        return np.r_[out[:5],np.array(out[5:]).ravel(),CONTACT_TOL_M-abs(delta).ravel()]
    def choose(v,force):
        q=point(tuple(v))
        gg,s,a,ax,orig,off,err,delta=q
        cop=s['cg'][:2]-lat.anchors(SC)[1,:2]
        pos=lat.anchors(SC)[1]
        f=np.array([0.,0.,SC.mass*9.81])
        force_residual=[]
        for side,F in enumerate((f*0.,f)):
            for axis in passive_axes(ank,side):
                M=np.cross(s['cg']-lat.anchors(SC)[side]-orig[side,axis],F)+np.cross(FOOT_CG-orig[side,axis],WEIGHT)
                force_residual.append(ax[side,axis]@M-spring_moment(ank,a[side],ax[side],side)[axis])
        return np.r_[geom_constraint(v),.085-abs(cop[0]),.045-abs(cop[1]),
                     .015-np.abs(force_residual) if force else []]
    tries=[]
    for include in (False,True):
        for v in (target,STANCE,(target+STANCE)/2):
            fit=minimize(lambda x:np.sum(((x-target)*[4,4,1,1,1,1,1])**2),v,
                         bounds=lat.LIMITS,constraints={'type':'ineq','fun':lambda x:choose(x,include)},
                         method='SLSQP',options=dict(maxiter=55,ftol=1.e-8,eps=2.e-6))
            violation=float(max(0.,-choose(fit.x,include).min()))
            tries.append((include,violation,fit.x))
    result={}
    for improved in (False,True):
        v=min((x for x in tries if x[0]==improved),key=lambda x:x[1])
        packed=point(tuple(v[2]))
        st=packed[1]
        feet=lat.anchors(SC)
        force=choose(v[2],True)
        passive_count=sum(len(passive_axes(ank,j)) for j in range(2))
        result['force_constrained' if improved else 'geometry_and_CoP']=dict(
            mixed_objective_only_for_solver=v[1],body_pose=v[2],ankle_pose_angle_deg=np.rad2deg(packed[2]),
            ankle_position_residual_mm=1000*abs(packed[-1]).max(),
            CoP_rel_mm=1000*(st['cg'][:2]-feet[1,:2]),
            max_passive_moment_mismatch_Nm=.015-np.min(force[-passive_count:]) if passive_count else 0.,
            closure_pass=bool(choose(v[2],improved).min()>-2.e-7))
    return result,geom_constraint


def replan(start,target,ank,geom_constraint):
    x=target.copy()
    trajectory=[]
    for i,t in enumerate(np.linspace(1.,0.,41)):
        wanted=start+t*(target-start)
        fit=minimize(lambda v:np.sum((v-wanted)**2)+.1*np.sum((v-x)**2),x,bounds=lat.LIMITS,
                     constraints={'type':'ineq','fun':geom_constraint},method='SLSQP',
                     options=dict(maxiter=28,ftol=1.e-8,eps=2.e-6))
        p=start if i==40 else fit.x
        residual=float(max(0.,-geom_constraint(p).min()))
        u=moved(p,ank,True)
        status,sol,matrix=run_frame(u,ank,'Short',single=i==0,fit=True)
        trajectory.append((dict(s=t,max_mixed_constraint_deficit=residual,short_status=status,
                                max_torque_Nm=sol.fun if status=='passed' else None,body_pose=p.tolist()),matrix))
        x=p
    trajectory.reverse()
    series=[x[0] for x in trajectory]
    conn=False
    if all(x['short_status']=='passed' for x in series):
        sol,_=joint.couple([x[1] for x in trajectory],2.5,2.5)
        conn=bool(sol.success)
    return dict(frames=len(series),geometry_pass=sum(x['max_mixed_constraint_deficit']<=2.e-7 for x in series),
                short_force_pass=sum(x['short_status']=='passed' for x in series),continuous_force=conn),series


def main():
    _,r1,r2=old.poses()
    results={}
    for label,end in [('24Nm',r1),('22Nm',r2)]:
        from paraxis_audit_cad import read
        old_frames=read(old.OUT/f'短时单足候选_{label}_准静态.csv')
        raw=[]
        for line in old_frames:
            x=np.array([float(line['body_X_mm'])/1000,float(line['body_Y_mm'])/1000,
                        *np.deg2rad([float(line[f'body_{a}_deg']) for a in ('roll','pitch','yaw')]),
                        float(line['plane_L_rad']),float(line['plane_R_rad'])])
            raw.append((x,line))
        book={}
        for ank in OPTIONS:
            frames=[]
            historical_matrices=[]
            for i,(x,oldrow) in enumerate(raw):
                u=moved(x,ank,False)
                g,st,a,axes,orig,off,err,delta=u
                torque=np.array([[float(oldrow[f'{leg}_M{q}_Nm']) for q in 'xyz'] for leg in 'LR'])
                forces=np.array([[float(oldrow[f'{leg}_F{q}_N']) for q in 'xyz'] for leg in 'LR'])
                demand=[]
                for j in range(2):
                    M=torque[j]-np.cross(orig[j,0],forces[j])+np.cross(FOOT_CG-orig[j,0],WEIGHT)
                    demand.append(axes[j,0]@M)
                status,sol,_=run_frame(u,ank,'B',single=i==len(raw)-1,fit=False)
                real,_,_=run_frame(u,ank,'B',single=i==len(raw)-1,fit=True)
                save_legacy_edge=(run_frame(u,ank,'B',single=i==len(raw)-1,fit=True,edge=.003)[0]
                                  if ank.name=='ideal_level' else None)
                if ank.name=='ideal_level':
                    historical_matrices.append(support_frame(u,ank,'Short',none_left=i==len(raw)-1,edge=.003)[0])
                roll_floor=(required_roll(u,ank,none_left=i==len(raw)-1)
                            if ank.name in ('coincident_pitch_roll_free','offset14_pitch_roll_free') else None)
                frames.append(dict(sample=i,closure_pass=bool(abs(delta).max()<=CONTACT_TOL_M and err.max()<=1.e-10),
                    force_only=status,combined_geometry_force=real,torque_peak_Nm=sol.fun if status=='passed' else None,
                    at_historical_3mm_edge=save_legacy_edge,
                    min_roll_holding_with_ideal_pitch_Nm=roll_floor,
                    left_roll_demand_Nm=demand[0],right_roll_demand_Nm=demand[1],max_offset_mm=1000*np.linalg.norm(delta,axis=-1).max(),
                    yaw_left_deg=np.rad2deg(a[0,2]),yaw_right_deg=np.rad2deg(a[1,2])))
            book[ank.name]=dict(fixed_pose_ankle_closure=sum(r['closure_pass'] for r in frames),
              relaxed_geometry_force_only=sum(r['force_only']=='passed' for r in frames),
              on_same_pose_geometry_and_force=sum(r['combined_geometry_force']=='passed' for r in frames),
              on_same_pose_geometry_force_continuous=sum(r['combined_geometry_force']=='passed' and r['torque_peak_Nm']<=11.16 for r in frames),
              optimally_distributed_roll_lower_bound_worst_frame_Nm=max(
                  (r['min_roll_holding_with_ideal_pitch_Nm'] for r in frames if r['min_roll_holding_with_ideal_pitch_Nm'] is not None),
                  default=None),
              terminal=frames[-1],worst_roll_holding_demand_Nm=np.max(np.abs(
                  [[r['left_roll_demand_Nm'],r['right_roll_demand_Nm']] for r in frames]),axis=0))
            if historical_matrices:
                sol,offset=joint.couple(historical_matrices,2.5,2.5)
                values=sol.x[offset[1:]-1] if sol.success else None
                book[ank.name]['legacy_3mm_joint']=dict(passed=bool(sol.success),frames=len(historical_matrices),
                    peak_Nm=float(max(values)) if sol.success else None,
                    terminal_peak_Nm=float(values[-1]) if sol.success else None)
            table(f'B3_{label}_{ank.name}_固定路径.csv',frames)
        # Replan the three most informative mechanisms, with anchored soles.
        for ank in [OPTIONS[i] for i in (1,4,6)]:
            trial,fn=optimize_end(end,ank)
            hit=trial['geometry_and_CoP']['body_pose']
            outcome,trajectory=replan(STANCE,hit,ank,fn)
            book[ank.name]['local_replan']=dict(terminal_search=trial,continuation=outcome)
            table(f'B3_{label}_{ank.name}_局部重规划.csv',trajectory)
        results[label]=book
        write('B3_空间踝与Roll力矩.json',results)
        print(label,[(k,v['fixed_pose_ankle_closure'],v.get('local_replan',{}).get('continuation')) for k,v in book.items()],flush=True)


if __name__=='__main__':
    main()
