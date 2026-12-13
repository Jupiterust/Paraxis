"""Finite split-tyre and A-centred passive roll sensitivity at archived poses."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation

import paraxis_round4_joint as joint
from paraxis_stage_d_common import CAP, DESIGN, EDGE, MU, baseline, dump, table


BANDS = np.array([[-.020,-.012],[.012,.020]])
R = DESIGN.aux_radius
M_CASTER = .23
CG_OFF = .002
G = 9.81
HOLD = 2.5


@dataclass(frozen=True)
class Roll:
    name: str
    stiffness: float
    half_deadband_deg: float = 0.
    progressive_Nm_rad3: float = 0.
    rest_deg: float = 0.
    stop_deg: float = 6.

    def potential(self, relative):
        delta = relative-np.deg2rad(self.rest_deg)
        extra = max(0., abs(delta)-np.deg2rad(self.half_deadband_deg))
        return .5*self.stiffness*extra**2 + .25*self.progressive_Nm_rad3*extra**4

    def demand(self, absolute, relative):
        # V'_spring + U'_gravity. CG is 2 mm below A at level, a sensitivity input.
        delta = relative-np.deg2rad(self.rest_deg)
        extra = max(0., abs(delta)-np.deg2rad(self.half_deadband_deg))
        return np.sign(delta)*(self.stiffness*extra+self.progressive_Nm_rad3*extra**3)+M_CASTER*G*CG_OFF*np.sin(absolute)


MODELS = (Roll('free',0.),Roll('linear_0p10',.10),Roll('linear_0p5',.5),
          Roll('linear_1p5',1.5),Roll('biased_0p5',.5,rest_deg=2.),
          Roll('deadband',.5,half_deadband_deg=2.),
          Roll('progressive',.10,progressive_Nm_rad3=48.),
          Roll('limited_3deg',.50,stop_deg=3.))


def normal_points(alpha, both_at_level=True):
    # For a positive roll about +X, positive axle offsets go uphill.
    n = np.array([0.,np.cos(alpha),np.sin(alpha)])
    radial = np.array([0.,R*np.sin(alpha),-R*np.cos(alpha)])
    offsets = BANDS.flatten() if both_at_level and abs(alpha)<1.e-12 else BANDS[:,int(alpha<0.)]
    return [(float(t), radial+t*n) for t in offsets]


def add_split(base, st, options, *, pin_original=None, adjust_allowance=.0, traction=False,
              extra_kg=0., cg_roll_deg=None, pivot_axes=None, cg_offsets=None):
    used = [(i,leg) for i,(leg,typ,_) in enumerate(base['contact_blocks']) if typ==2]
    old_size = len(base['bounds'])
    if cg_offsets is not None:
        cg_offset = np.asarray(cg_offsets)
    elif cg_roll_deg:
        cg_offset = np.array([[0., CG_OFF*np.sin(np.deg2rad(cg_roll_deg.get(j,0.))),
                                  -CG_OFF*np.cos(np.deg2rad(cg_roll_deg.get(j,0.)))] for j in range(2)])
    else:
        cg_offset = np.zeros((2,3))
    size = old_size+sum(3*len(options[leg][0]) for _,leg in used)
    def expanded(m):
        return np.pad(m,((0,0),(0,size-old_size)))
    eq, ub, mp = (expanded(base[k]) for k in ('eq','ub','m_motor'))
    eq_rhs, ub_rhs = list(base['b']), list(base['u'])
    f = expanded(base['force'].reshape(18,old_size))
    bd = list(base['bounds'])
    static_motor = base['g_motor'].copy()
    co = (M_CASTER*cg_offset.sum(0) + extra_kg*(st['xyz'][:,5].sum(0)-
           2*np.array([-.075*np.sin(st['pitch']),0.,.075*np.cos(st['pitch'])])))/15.
    eq[3:6] -= np.cross(co,eq[:3].T).T
    for leg in range(2):
        increment_st = -G*extra_kg*(st['decode'][leg]@st['j'][leg,5,2])
        increment_st += -G*M_CASTER*(st['decode'][leg]@np.cross(st['angular'][leg].T,cg_offset[leg])[:,2])
        static_motor[4*leg:4*leg+4] += increment_st
    d_st = static_motor-base['g_motor']
    ub_rhs[-16:] = np.array(ub_rhs[-16:])+np.r_[d_st,-d_st]
    extra_eq, extra_b, extra_ub, extra_u = [], [], [], []
    data = {}
    for block,leg in used:
        src = slice(3*block,3*block+3)
        bd[src] = ((0.,0.),)*3
        nodes, passive, stop_sign = options[leg]
        caster_moment = np.zeros(size)
        band = []
        center = np.array([0.,0.,-R])
        for t, vector, expected in nodes:
            i = len(bd)
            dst = slice(i,i+3)
            bd.extend(((0.,0.), (None,None) if traction else (0.,0.),
                       (0.,None) if expected is None else (expected,expected)))
            eq[:, dst] = eq[:,src]
            r = vector-center
            eq[3:6,dst] += np.cross(r,np.eye(3)).T
            mp[4*leg:4*leg+4,dst] = st['decode'][leg] @ (
                st['j'][leg,5]+np.cross(st['angular'][leg].T,r).T).T
            ub[:,dst] = ub[:,src]
            delta = mp[:,dst]-mp[:,src]
            ub[-16:,dst] += np.vstack((-delta,delta))
            f[9*leg+6:9*leg+9,dst] = np.eye(3)
            h = pivot_axes.get(leg,[1.,0.,0.]) if pivot_axes else [1.,0.,0.]
            caster_moment[dst] = h @ np.cross(vector,np.eye(3)).T
            band.append((t,i,vector))
        data[leg] = (band,caster_moment)
        if passive is not None:
            if stop_sign:
                extra_ub.append(-stop_sign*caster_moment)
                extra_u.append(-stop_sign*passive)
            else:
                extra_eq.append(caster_moment)
                extra_b.append(passive)
    if pin_original is not None:
        values = np.array([float(pin_original[f'{leg}{part}_F{axis}_N']) for leg in 'LR' for part in 'EWA' for axis in 'xyz'])
        extra_ub.extend(np.concatenate((f,-f)))
        extra_u.extend(np.r_[values+adjust_allowance,-values+adjust_allowance])
    # Move the old torque epigraph to the last column so coupled-force solves can reuse the original infrastructure.
    order = np.r_[np.arange(old_size-1), np.arange(old_size,size), old_size-1]
    inv = np.argsort(order)
    q = dict(eq=np.vstack([eq,*extra_eq])[:,order], b=np.r_[eq_rhs,extra_b],
             ub=np.vstack([ub,*extra_ub])[:,order], u=np.r_[ub_rhs,extra_u],bounds=[bd[i] for i in order],
             force=f[:,order].reshape(2,3,3,size), m_motor=mp[:,order],g_motor=static_motor,
             xy_blocks=base['contact_blocks'],caster_xy=st['xyz'][:,5,:2],com_xy=base['com'][:2]+co[:2])
    data = {leg: ([(t,int(inv[idx]),r) for t,idx,r in band], moment[order]) for leg,(band,moment) in data.items()}
    return q, data, co


def fixed_lp(q):
    obj=np.zeros(len(q['bounds']))
    obj[-1]=1.
    return linprog(obj,A_ub=q['ub'],b_ub=q['u'],A_eq=q['eq'],b_eq=q['b'],bounds=q['bounds'],method='highs')


def summary(x,q,data,co,source,idx):
    tau=-(q['m_motor']@x+q['g_motor'])
    F=q['force']@x
    utilization=np.divide(np.linalg.norm(F[:,:,:2],axis=-1),MU*F[:,:,2],
                         out=np.zeros((2,3)),where=F[:,:,2]>1.e-8)
    result=dict(step=idx,stage=source['stage'],peak_Nm=max(abs(tau)),max_friction_use=utilization.max(),
                CoM_change_x_mm=1000*co[0],CoM_change_y_mm=1000*co[1],CoM_change_z_mm=1000*co[2],
                balance_residual=float(max(abs(q['eq']@x-q['b']))))
    for j in range(8):
        result[f'M{j+1}_Nm']=tau[j]
    for leg in range(2):
        for j,flag in enumerate('EWA'):
            for k,axis in enumerate('xyz'):
                result[f'{"LR"[leg]}{flag}_F{axis}_N']=F[leg,j,k]
    for leg,(band,pivot_moment) in data.items():
        h='LR'[leg]
        result[f'{h}_roll_moment_at_A_Nm']=pivot_moment@x
        for sign,label in ((-1,'minus'),(1,'plus')):
            values=np.array([x[j:j+3] for t,j,r in band if sign*t>0.])
            if not len(values):
                values=np.zeros((1,3))
            n=values[:,2].sum()
            result[f'{h}_{label}_N']=n
            result[f'{h}_{label}_friction_use']=abs(values[:,1].sum())/(MU*n) if n>1.e-8 else 0.
    xy=[xy for leg,typ,xy in q['xy_blocks'] if typ!=2 and F[leg,typ,2]>1.e-7]
    for leg,(band,_) in data.items():
        if F[leg,2,2]>1.e-7:
            xy.extend(q['caster_xy'][leg]+r[:2] for t,j,r in band if q['bounds'][j+2][1]!=0.)
    if len(xy)>2 and np.linalg.matrix_rank(np.asarray(xy)-xy[0],tol=1.e-8)==2:
        hull=ConvexHull(np.asarray(xy))
        result['support_area_mm2']=hull.volume*1.e6
        result['support_margin_mm']=1000*min(-(hull.equations[:,:2]@q['com_xy']+hull.equations[:,2]))
    return result


def cases_fixed(raw,records,sole,cx):
    sample=sorted(set(range(484,497)) | set(range(790,799)) | set(range(1077,1090)) | {158,159,160})
    matrices,err=joint.assemble([records[i] for i in sample],sole,cx,MU,EDGE,CAP,15.,{},.10)
    assert err is None
    level=[(t,v,None) for t,v in normal_points(0.)]
    rows=[]
    for idx,base in zip(sample,matrices):
        carrier=records[idx]['config']
        for policy,dof in [(p,d) for p in ('both','Lminus','Lplus') for d in ('fixed','rebalanced')]:
            opts={j:(level,None,0) for j in range(2)}
            if policy!='both':
                if 'A' not in raw[idx]['L_mode']:
                    continue
                sign=-1 if policy=='Lminus' else 1
                opts[0]=([r for r in level if sign*r[0]>0],None,0)
            q,s,co=add_split(base,carrier,opts,pin_original=raw[idx] if dof=='fixed' else None)
            sol=fixed_lp(q)
            row=dict(case=policy,resultants=dof,step=idx,solver_status=sol.status,solver_message=sol.message)
            if sol.success:
                row.update(summary(sol.x,q,s,co,raw[idx],idx))
            rows.append(row)
    coupled=[]
    mp={idx:m for idx,m in zip(sample,matrices)}
    for label, seq in [('left_contact',range(484,497)),('seam',range(790,799)),('right_contact',range(1077,1090))]:
        # Original zero onset and 10 N terminal requirements survive in assemble().
        for policy in ('both','Lminus','Lplus'):
            setups=[]
            for i in seq:
                left=[r for r in level if policy=='both' or (policy=='Lminus')==(r[0]<0)]
                opts={0:(left,None,0),1:(level,None,0)}
                setups.append(add_split(mp[i],records[i]['config'],opts))
            result,offset=joint.couple([q for q,_,_ in setups],HOLD,HOLD)
            for j,i in enumerate(seq):
                row=dict(segment=label,policy=policy,step=i,coupled_status=result.status)
                if result.success:
                    q,s,co=setups[j]
                    row.update(summary(result.x[offset[j]:offset[j+1]],q,s,co,raw[i],i))
                coupled.append(row)
    table('D3_固定与重分配逐帧.csv',rows)
    table('D3_局部连续反力.csv',coupled)
    return rows,coupled,mp


def tilt_dual_angle(step_mm):
    step=step_mm/1000
    # For equal band widths, the two lower edges are separated by 32 mm.
    return np.arcsin(step/.032)


def tilt_cases(raw,records,mp):
    out=[]
    terrain=(0.,1.,2.,4.)
    levels=(0.,-3.,3.,-5.,5.)
    models=(None,*MODELS)
    for idx, gamma_deg, step_mm, law in product((490,794,1082,1089),levels,terrain,models):
        gamma=np.deg2rad(gamma_deg)
        alpha=gamma if law is None else tilt_dual_angle(step_mm)
        relative=alpha-gamma
        limit_ok=law is None or abs(relative)<=np.deg2rad(law.stop_deg)+1.e-10
        opts=[(t,r,None) for t,r in normal_points(alpha)]
        plus=min(r[1][2] for r in opts if r[0]>0.)
        minus=min(r[1][2] for r in opts if r[0]<0.)
        g0=min(minus,plus-step_mm/1000)+R
        geom_active = [r for r in opts if abs(r[1][2]+R-(g0+(step_mm/1000 if r[0]>0 else 0.)))<1.e-9]
        req=None if law is None else law.demand(alpha,relative)
        stop_sign=0 if law is None or abs(abs(relative)-np.deg2rad(law.stop_deg))>1.e-9 else np.sign(relative)
        key='rigid' if law is None else law.name
        for lateral,added in ((False,0.),(True,0.),(False,.05)):
            row=dict(step=idx,model=key,carrier_roll_deg=gamma_deg,ground_plus_step_mm=step_mm,
                     axle_roll_deg=np.rad2deg(alpha),passive_relative_deg=np.rad2deg(relative),
                     eligible_bands=''.join('-+'[int(s>0)] for s in sorted({np.sign(r[0]) for r in geom_active})),
                     local_ground_tangent_offset_mm=g0*1000,zero_local_vertical_shift=bool(abs(g0)<1.e-9),
                     demand_Nm=req,stop_active=bool(stop_sign),lateral_tyre_force_allowed=lateral,added_mass_each_kg=added)
            if not limit_ok:
                out.append(dict(row,solver_status='passive stop travel exceeded'))
                continue
            other=[(t,r,None) for t,r in normal_points(0.)]
            q,s,co=add_split(mp[idx],records[idx]['config'],{0:(geom_active,req,stop_sign),1:(other,None,0)},
                            traction=lateral,extra_kg=added,cg_roll_deg={0:np.rad2deg(alpha)})
            sol=fixed_lp(q)
            row['solver_status']=sol.status
            if sol.success:
                row.update(summary(sol.x,q,s,co,raw[idx],idx))
            out.append(row)
    table('D3_A点被动Roll及地面高差.csv',out)
    return out


def carrier_fixed_axis(raw,records,mp):
    """Point tests of one fixed support bracket in the rotating CPE link frame."""
    output=[]
    nominal=records[1089]['config']['angle'][0]
    for i,gamma_deg,step_mm,law in product((490,794,1082,1089),(-5.,0.,5.),(0.,1.,2.),
                                            (MODELS[0],MODELS[2],MODELS[5])):
        st=records[i]['config']
        p=st['angle'][0]-nominal
        h=np.array([np.cos(p),0.,np.sin(p)])
        carrier=np.deg2rad(gamma_deg)
        step=step_mm/1000
        alpha_arg=step/(.032*h[0]) if abs(h[0])>1.e-9 else np.inf
        row=dict(step=i,model=law.name,bracket_fixed_in_CPE=True,brace_direction_X=h[0],brace_direction_Y=h[1],
                 brace_direction_Z=h[2],brace_inclination_deg=np.rad2deg(p),carrier_roll_deg=gamma_deg,
                 ground_plus_step_mm=step_mm)
        if abs(alpha_arg)>1.:
            output.append(dict(row,status='dual_band_geometry_unreachable'))
            continue
        alpha=np.arcsin(alpha_arg)
        u=alpha-carrier
        if abs(u)>np.deg2rad(law.stop_deg)+1.e-10:
            output.append(dict(row,status='stop_range_exceeded'))
            continue
        axle=Rotation.from_rotvec(alpha*h).apply([0.,1.,0.])
        vertical=np.array([0.,0.,1.])
        proj=vertical-axle*axle[2]
        center=-R*proj/np.linalg.norm(proj)
        offsets=BANDS.flatten() if abs(axle[2])<1.e-12 else BANDS[:,int(axle[2]<0.)]
        points=[(t,center+t*axle,None) for t in offsets]
        pad=min(v[2]+R-(step if t>0 else 0.) for t,v,_ in points)
        assert all(abs(v[2]+R-(step if t>0 else 0.)-pad)<1.e-10 for t,v,_ in points)
        cm=Rotation.from_rotvec(alpha*h).apply([0.,0.,-CG_OFF])
        torque=law.demand(0.,u)+M_CASTER*G*np.cross(h,cm)[2]
        q,data,co=add_split(mp[i],st,{0:(points,torque,0),1:([(t,v,None) for t,v in normal_points(0.)],None,0)},
                             pivot_axes={0:h},cg_offsets=[cm,[0.,0.,-CG_OFF]])
        fit=fixed_lp(q)
        row.update(status='pass' if fit.success else 'force_fail',solver_status=fit.status,
                   actual_axle_tilt_deg=np.rad2deg(np.arcsin(axle[2])),hinge_relative_deg=np.rad2deg(u),
                   hinge_moment_Nm=torque,pad_height_shift_mm=pad*1000)
        if fit.success:
            row.update(summary(fit.x,q,data,co,raw[i],i))
        output.append(row)
    table('D3_CPE固定安装相位A轴对照.csv',output)
    return output


def sole_ground(roll,hub,step,k_left,k_right,independent=False):
    # Two equivalent normal springs at the tyre band centrelines, rest offset included.
    gz = np.array([0.,step])
    alpha = 0. if independent else roll
    t = np.array([-.016,.016])
    rad_z = -R*np.cos(alpha)
    r_y = R*np.sin(alpha)+t*np.cos(alpha)
    depths = np.maximum(0.,gz-(hub+rad_z+t*np.sin(alpha)))
    loads = np.array([k_left,k_right])*depths
    return loads, r_y, depths


def load_sweep(raw,records,mp):
    rows=[]
    modes = [(None,k,False) for k in (4000.,10000.,30000.)]
    modes += [(l,10000.,False) for l in MODELS]
    modes += [(None,4000.,True),(None,10000.,True)]
    for gamma_deg,step_mm,(law,k,independent) in product((0.,3.,5.),(0.,1.,2.),modes):
        gamma=np.deg2rad(gamma_deg)
        step=step_mm/1000
        for hub_mm in np.linspace(3.,-6.,37):
            h=R+hub_mm/1000
            if law is None:
                alpha=gamma
                hit=False
                residual=None
            else:
                lim=np.deg2rad(law.stop_deg)
                lo,hi=gamma-lim,gamma+lim
                def residual_fun(x):
                    F,y,_=sole_ground(x,h,step,k,k)
                    return law.demand(x,x-gamma)-F@y
                if residual_fun(lo)*residual_fun(hi)<=0.:
                    # Scan all brackets, keeping stable roots of the total potential.
                    grid=np.linspace(lo,hi,17)
                    stable=[]
                    for a,b in zip(grid,grid[1:]):
                        if residual_fun(a)<=0.<=residual_fun(b):
                            stable.append(brentq(residual_fun,a,b))
                    alpha=min(stable,key=lambda n: abs(n-gamma)) if stable else brentq(residual_fun,lo,hi)
                    hit=False
                else:
                    alpha=lo if residual_fun(lo)>0. else hi
                    hit=True
                residual=residual_fun(alpha)
            f,y,dep=sole_ground(alpha,h,step,k,k,independent)
            nodes=[]
            for j,t in enumerate((-.016,.016)):
                contact_alpha=0. if independent else alpha
                rz=R*-np.cos(contact_alpha)+t*np.sin(contact_alpha)
                nodes.append((t,np.array([0.,y[j],rz]),f[j]))
            key='independent_vertical_treads' if independent else 'elastic_treads_rigid_axle' if law is None else law.name
            row=dict(carrier_roll_deg=gamma_deg,step_mm=step_mm,model=key,tread_stiffness_N_mm=k/1000,
                     hub_height_delta_mm=hub_mm,axle_roll_deg=np.rad2deg(alpha),min_band_N=min(f),
                     negative_band_N=f[0],positive_band_N=f[1],N_sum=f.sum(),max_deflection_mm=1000*max(dep),
                     hold_roll_Nm=f@y,stop_active=hit,equilibrium_residual_or_stop_Nm=residual,
                     negative_band_gap_mm=(h-R*np.cos(0. if independent else alpha)-.016*np.sin(0. if independent else alpha))*1000,
                     positive_band_gap_mm=(h-R*np.cos(0. if independent else alpha)+.016*np.sin(0. if independent else alpha)-step)*1000)
            # Match this force-displacement law to the archived wheel modes in the final geometry;
            # hub_delta is equivalent here to a uniform local pad offset, not moving the other three contacts.
            if f.sum()<85 and min(f)>=0.:
                other=[(t,r,None) for t,r in normal_points(0.)]
                q,s,co=add_split(mp[1089],records[1089]['config'],{0:(nodes,None,0),1:(other,None,0)},
                                cg_roll_deg={0:np.rad2deg(alpha)} if law is not None else None)
                fit=fixed_lp(q)
                row['whole_body_lp_status']=fit.status
                if fit.success:
                    row.update(summary(fit.x,q,s,co,raw[1089],1089))
            rows.append(row)
    table('D3_弹性胎面连续加载对照.csv',rows)
    return rows


def main():
    raw,records,sole,cx=baseline()
    fixed,coupled,mp=cases_fixed(raw,records,sole,cx)
    # Include the left-caster onset in the compliance survey.
    assert 490 in mp
    tilted=tilt_cases(raw,records,mp)
    installed=carrier_fixed_axis(raw,records,mp)
    races=load_sweep(raw,records,mp)
    radius=np.hypot(R,.020)
    sweep=[dict(roll_deg=a,maximum_rigid_surface_displacement_mm=2000*radius*np.sin(np.deg2rad(a)/2),
                axial_sweep_increment_mm=1000*(R*np.sin(np.deg2rad(a))+.020*(np.cos(np.deg2rad(a))-1.)))
           for a in (1.,2.,3.,5.,6.,10.)]
    table('D3_A点转轴包络上界.csv',sweep)
    # Verify the implemented spring torque by independent differentiation of V+U.
    for law,rel in product(MODELS,np.linspace(-.1,.1,21)):
        eps=1.e-6
        U=lambda x: law.potential(x)-M_CASTER*G*CG_OFF*np.cos(x+.04)
        assert abs((U(rel+eps)-U(rel-eps))/(2*eps)-law.demand(rel+.04,rel))<1.e-7
    rest=[]
    for law,gamma in product(MODELS,(-5.,0.,5.)):
        roll=np.deg2rad(gamma)
        bound=np.deg2rad(law.stop_deg)
        torque=lambda a: law.demand(a,a-roll)
        lo,hi=roll-bound,roll+bound
        equilibrium=brentq(torque,lo,hi) if torque(lo)*torque(hi)<=0. else (lo if torque(lo)>0. else hi)
        eps=1.e-6
        hold=torque(0.)
        rest.append(dict(model=law.name,carrier_roll_deg=gamma,unloaded_axle_roll_deg=np.rad2deg(equilibrium),
                         unloaded_relative_roll_deg=np.rad2deg(equilibrium-roll),
                         local_return_stiffness_Nm_rad=(torque(equilibrium+eps)-torque(equilibrium-eps))/(2*eps),
                         hold_flat_demand_Nm=hold,minimum_flat_normal_for_moment_N=abs(hold)/.020,
                         target_within_stop=abs(gamma)<=law.stop_deg))
    table('D3_悬空回中与低载荷容量.csv',rest)
    dump('D3_分带与被动Roll汇总.json',dict(fixed_count=len(fixed),coupled_count=len(coupled),tilt_count=len(tilted),
         load_count=len(races),fixed_CPE_axis_count=len(installed),sweep=sweep,comparison_at_terminal=[r for r in fixed if r['step']==1089],
         nominal_added_mass_each_kg=.05, assumed_caster_mass_kg=M_CASTER, roll_cg_drop_mm=1000*CG_OFF,
         model_parameters=[vars(l) for l in MODELS], initial_scene='archived planar chassis and rest wheel positions',
         one_band_formula='support separation = 32 mm × abs(sin axle roll)', source_provenance='D3 analytic and quasi-static case sensitivities'))
    print(len(fixed),len(coupled),len(tilted),len(races),flush=True)


if __name__ == '__main__':
    main()
