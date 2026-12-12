"""Bounded contact-preserving N0372 path replanning in the existing plane."""

from itertools import product
import argparse

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq, minimize

import paraxis_contact_paths as paths
import paraxis_round4_joint as joint
import paraxis_staged_foot as foot
import search_footwheel as fivebar
from paraxis_stage_d_common import CAP, DESIGN, EDGE, MU, baseline, chain_angles, dump, table


LIMITS = np.array([[-.015, .015], [-.018, .018], [-.024, .024], [-.015, .015]])
WINDOWS = (35., 38., 40.)
PHASE = np.rad2deg(foot.m.PHASE)
TARGET_BOUNDS_DEG = (-24., 24.)
PITCH_CHANGE_DEG = 12.


def taper(indices, start, end):
    t = np.clip((indices-start)/(end-start), 0., 1.)
    return t*t*(3.-2.*t)


class Family:
    def __init__(self, archived):
        k = len(archived)
        self.i = np.arange(k)
        self.height = np.array([r['h'] for r in archived])
        self.pitch = np.rad2deg([r['config']['pitch'] for r in archived])
        self.world_q = np.rad2deg([r['config']['q'][:,:,0] for r in archived])+self.pitch[:, None, None]
        self.xyz = np.array([r['config']['xyz'] for r in archived])
        self.tilt = np.array([r['config']['angle'] for r in archived])
        self.modes = np.array([r['mode'] for r in archived])
        self.planted = [np.char.find(self.modes[:, j], 'E') >= 0 for j in range(2)]
        self.world_x = np.where(self.planted[1], self.xyz[0, 1, 3, 0]-self.xyz[:, 1, 3, 0], 0.)
        self.world_x[794:] = self.world_x[793]
        for j in range(2):
            anchored = self.xyz[self.planted[j], j, 3, 0]+self.world_x[self.planted[j]]
            assert np.ptp(anchored) < 2.e-6

    def geometry(self, param_mm):
        first, early, x0, right = np.asarray(param_mm)/1000
        rise = first*(taper(self.i, 118, 159)-taper(self.i, 345, 390))
        rise += early*(taper(self.i, 10, 85)-taper(self.i, 85, 151))
        rise += right*(taper(self.i, 594, 632)-taper(self.i, 794, 857))
        h = self.height+rise
        world = self.world_q.copy()
        dx = x0*(1-taper(self.i, 0, 130))
        ce = DESIGN.lengths[2]
        fixed_cz = self.xyz[:,:,0,2]-rise[:, None]
        shifted_cx = -np.sqrt(np.maximum(DESIGN.lengths[0]**2-fixed_cz**2, 0))
        locked_delta = (self.xyz[:,:,0,0]-shifted_cx)
        # E+W fixes world CPE inclination and implies body x from the frozen foot.
        dx += locked_delta[159,0]*(taper(self.i, 118, 159)-taper(self.i, 348, 390))
        dx[159:349] = locked_delta[159:349,0]
        dx += locked_delta[632,1]*(taper(self.i, 594, 632)-taper(self.i, 793, 857))
        dx[632:794] = locked_delta[632:794,1]
        dx[794:] += (locked_delta[793,1]-dx[794])*(1.-taper(self.i[794:],794,857))
        valid = np.ones(len(h), dtype=bool)
        for j in range(2):
            moved = abs(rise)+abs(dx)>1.e-11
            eonly = (self.modes[:,j]=='E') & moved
            e_x = self.xyz[eonly,j,3,0]-dx[eonly]
            xy = np.column_stack((e_x, .05-h[eonly]))*1000
            if eonly.any():
                values, valid_ik = fivebar.inverse(np.broadcast_to(DESIGN.row[:10], (len(xy),10)), xy)
                world[eonly,j] = np.stack((fivebar.azimuth(values[0]),fivebar.azimuth(values[1])), axis=-1)
                valid[eonly] &= valid_ik
            wheeled = (self.modes[:,j]!='E') & (abs(rise)>1.e-11)
            if wheeled.any():
                q, regular = paths.solve_flat(DESIGN,
                    np.column_stack((fixed_cz[wheeled,j], self.tilt[wheeled,j])), 0.)
                world[wheeled,j] = np.rad2deg(q)
                valid[wheeled] &= regular
        return world, h, dx, valid

    def pitch_schedule(self, world, window=None, utilization=1.):
        shifts = world-PHASE
        lo, hi = shifts.min((1,2)), shifts.max((1,2))
        lower = np.maximum(self.pitch-PITCH_CHANGE_DEG, TARGET_BOUNDS_DEG[0])
        upper = np.minimum(self.pitch+PITCH_CHANGE_DEG, TARGET_BOUNDS_DEG[1])
        if window is None:
            target = (hi+lo)/2
        else:
            left, right = np.maximum(hi-window,lower), np.minimum(lo+window,upper)
            target = np.where(left<=right,np.clip(self.pitch,left,right),(hi+lo)/2)
        raw = np.clip(target,lower,upper)
        filtered = gaussian_filter1d(raw-self.pitch, 3.,mode='nearest')+self.pitch
        if window is not None:
            # Finite transition guard prevents smoothing from violating a feasible numeric window.
            filtered = np.where(left<=right, np.clip(filtered,left,right), np.clip(filtered,lower,upper))
        return self.pitch+utilization*(filtered-self.pitch)

    def minimum_relaxed(self, param_mm):
        world, _, _, ok = self.geometry(param_mm)
        q = world-PHASE
        lo = np.maximum(self.pitch-PITCH_CHANGE_DEG,TARGET_BOUNDS_DEG[0])
        hi = np.minimum(self.pitch+PITCH_CHANGE_DEG,TARGET_BOUNDS_DEG[1])
        p = np.clip((q.min((1,2))+q.max((1,2)))/2, lo, hi)
        return float(np.max(abs(q-p[:,None,None]))) if ok.all() else 180.


def motors(data):
    return np.array([[float(r[f'M{j+1}_angle_rel_deg']) for j in range(8)] for r in data])


def bounds_per_motor(angles):
    lo, hi = angles.min(0), angles.max(0)
    return [dict(motor=f'M{j+1}', min_deg=lo[j], max_deg=hi[j], travel_deg=hi[j]-lo[j],
                 interval_mid_deg=(lo[j]+hi[j])/2, sample_median_deg=np.median(angles[:,j]))
            for j in range(8)]


def follow_seams(fam, base, world, pitch, cx):
    for step in (348,793):
        record=base[step]
        leg=0 if step==348 else 1
        law=record['law']
        model=law[leg] if isinstance(law,tuple) else law
        def error(p):
            st=foot.prepare(DESIGN,foot.m.orientations(np.deg2rad(world[step]-p)),np.deg2rad(p))
            if st is None:
                return np.nan
            ref,_=foot.reference(st,law)
            return -model.stiffness*(ref[leg]+model.rest)+foot.FOOT_MASS*foot.m.G*cx
        center=fam.pitch[step]
        grid=np.unique(np.r_[np.arange(center-12.,center+12.1,1.),center])
        roots=[]
        for lo,hi in zip(grid,grid[1:]):
            if error(lo)*error(hi)<0.:
                roots.append(brentq(error,lo,hi,xtol=1.e-10))
        if not roots:
            continue
        root=min(roots,key=lambda p:abs(p-center))
        lock=taper(fam.i,step-34,step)-taper(fam.i,step+1,step+35)
        guide=fam.pitch+(root-fam.pitch[step])
        pitch=pitch*(1-lock)+guide*lock
    # With zero clearance and the historical free stow model, the first air
    # samples are anchored to the unloaded seam. The next touchdown is also pinned.
    gate=taper(fam.i,613,630)-taper(fam.i,633,651)
    return pitch*(1-gate)+fam.pitch*gate


def replay_candidate(fam, base, sole, cx, param, desired, pitch_fraction, seam_lock=False, diagnose_jump=False):
    world, height, dx, regular = fam.geometry(param)
    pitch = fam.pitch_schedule(world,desired,pitch_fraction)
    if seam_lock:
        pitch=follow_seams(fam,base,world,pitch,cx)
    changed = world-pitch[:,None,None]
    peak = float(np.max(abs(changed-PHASE)))
    rows = []
    stops = []
    contacts = []
    minimum = np.full(4, np.inf)
    max_step_geom = 0.
    st_prev = None
    all_q = foot.m.orientations(np.deg2rad(changed))
    proxy_gap = foot.m.kinematic_clearance(DESIGN,all_q)
    for i, r in enumerate(base):
        st = foot.prepare(DESIGN,all_q[i],np.deg2rad(pitch[i]))
        if not regular[i] or st is None:
            stops.append((i,'closure'))
            continue
        world_pts = st['xyz']+[fam.world_x[i]+dx[i], 0., height[i]]
        for leg, flag in enumerate(fam.planted):
            if flag[i] and abs(world_pts[leg,3,0]-fam.xyz[0,leg,3,0])>2.e-6:
                stops.append((i,'fixed_sole_x'))
        if min(world_pts[:,:3,2].ravel()) < .007-2.e-6:
            stops.append((i,'rod_ground_proxy'))
        finite = chain_angles(st)
        minimum = np.minimum(minimum,finite.min(0))
        if st_prev is not None:
            max_step_geom = max(max_step_geom,np.linalg.norm(world_pts-st_prev,axis=-1).max())
        st_prev = world_pts
        rows.append(dict(r,h=height[i],config=st))
        contacts.append(dict(step=i, body_x_mm=(fam.world_x[i]+dx[i])*1000, first_O_height_mm=height[i]*1000,
                       **{f'{leg}_{name}_world_{axis}_mm': world_pts[j,k,l]*1000
                          for j,leg in enumerate('LR') for k,name in enumerate('CDPEWA') for l,axis in enumerate('xyz')},
                       **{f'{leg}_{name}_deg':finite[j,l] for j,leg in enumerate('LR')
                          for l,name in enumerate(('ODP','OCP','CPD','EPD'))}))
    rec = dict(parameters_mm=param, requested_window=desired,pitch_fraction=pitch_fraction, seam_lock=seam_lock,angle_peak_deg=peak,
               pitch_min_deg=float(min(pitch)), pitch_max_deg=float(max(pitch)), geometry_failures=stops,
               projected_proxy_min_mm=float(proxy_gap*1000), first_touch_height_mm=height[159]*1000,
               greatest_adjacent_center_jump_mm=float(max_step_geom*1000), min_fold_deg=minimum.tolist())
    rec['at关键帧']=[dict(step=i, height_mm=height[i]*1000, pitch_deg=pitch[i], body_x_mm=(fam.world_x[i]+dx[i])*1000,
                          max_angle_deg=float(abs(changed[i]-PHASE).max()))
                   for i in (0,158,159,160,348,349,631,632,793,794,795,1089)]
    if stops or proxy_gap < -2.e-6:
        rec['status'] = 'geometry'
        return rec, None
    matrices, issue = joint.assemble(rows,sole,cx,MU,EDGE,CAP,15.,{},.10)
    if matrices is None:
        rec.update(status='contact_geometry',failed_step=issue)
        return rec, None
    fit, offsets = joint.couple(matrices,2.5,2.5)
    if not fit.success:
        from scipy.optimize import linprog
        fails = []
        for i, m in enumerate(matrices):
            cost = np.zeros(len(m['bounds']))
            cost[-1] = 1
            v = linprog(cost,A_eq=m['eq'],b_eq=m['b'],A_ub=m['ub'],b_ub=m['u'],bounds=m['bounds'],method='highs')
            if not v.success:
                fails.append(i)
        rec.update(status='force',solver_message=fit.message,pointwise_failed=fails)
        if diagnose_jump and not fails:
            bounds=[]
            lo,hi=2.5,8.
            v,_=joint.couple(matrices,hi,hi)
            bounds.append(dict(adjacent_limit_N=hi,feasible=bool(v.success)))
            if v.success:
                for _ in range(7):
                    mid=(lo+hi)/2
                    trial,_=joint.couple(matrices,mid,mid)
                    bounds.append(dict(adjacent_limit_N=mid,feasible=bool(trial.success)))
                    if trial.success:
                        hi=mid
                    else:
                        lo=mid
                rec['sufficient_sample_increment_N']=hi
                rec['insufficient_sample_increment_N']=lo
            rec['sample_jump_diagnostic']=bounds
        return rec, None
    series = joint.summarize(matrices,fit.x,offsets,rows,MU,sole,.10)
    for x,y in zip(series,contacts):
        x.update(y)
    r = motors(series)
    torque = np.array([[f[f'M{j+1}_Nm'] for j in range(8)] for f in series])
    rec.update(status='passed_quasistatic_samples',angle_peak_deg=float(abs(r).max()),motor_bounds=bounds_per_motor(r),
               peak_torque_Nm=float(abs(torque).max()),peak_torque_step=int(np.unravel_index(abs(torque).argmax(),torque.shape)[0]),
               minimum_cop_mm=float(min(f['loaded_sole_min_CoP_mm'] for f in series if f['loaded_sole_min_CoP_mm'] is not None)),
               peak_friction_use=float(max(f['friction_use'] for f in series)),
               min_geometric_support_mm=float(min(f['geometric_support_margin_mm'] for f in series)),
               maximum_active_step_deg=float(np.max(abs(np.diff(r,axis=0)))),
               angle_margins={str(int(w)):w-float(abs(r).max()) for w in WINDOWS},
               start_stagger_mm=float(abs(contacts[0]['L_E_world_x_mm']-contacts[0]['R_E_world_x_mm'])),
               terminal_min_sole_mm=float(min(series[-1][s+'_clearance_mm'] for s in 'LR')))
    return rec, series


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seam-refine',action='store_true')
    parser.add_argument('--force-jump-diagnostic',action='store_true')
    options=parser.parse_args()
    raw, base, sole, cx = baseline()
    fam = Family(base)
    if options.seam_refine:
        fine_seam(raw,base,sole,cx,fam)
        return
    if options.force_jump_diagnostic:
        diagnostics=[]
        for j,k in enumerate((.25,2.5,8.)):
            x=np.array([0.,0.,0.,k])
            rec,_=replay_candidate(fam,base,sole,cx,x,39.5,1.,True,True)
            diagnostics.append(rec)
        dump('D1_接缝载荷变化诊断.json',diagnostics)
        return
    limits = LIMITS*1000
    mesh = [np.array(x) for x in product(*(np.linspace(lo,hi,3) for lo,hi in limits))]
    geometry_only = [(fam.minimum_relaxed(x),x) for x in mesh]
    geometry_only.sort(key=lambda a:a[0])
    seeds = [np.zeros(4), *[v for _,v in geometry_only[:3]]]
    diagnostics = []
    refinements = []
    for start in seeds:
        fit = minimize(fam.minimum_relaxed,start,method='Powell',bounds=limits,
                       options={'maxiter':20,'maxfev':210,'xtol':.05,'ftol':1e-5})
        diagnostics.append(dict(start_mm=start,final_mm=fit.x,angle_deg=fit.fun,nfev=fit.nfev,
                                status=fit.status,message=str(fit.message)))
        refinements.append(fit.x)
    plan = [(np.zeros(4),w,1.,False) for w in WINDOWS]+[(np.zeros(4),None,0.,False)]
    plan.extend([(np.zeros(4),w,1.,True) for w in (35.,38.,39.5,None)])
    for amp in (-12.,-6.,4.,8.,12.):
        plan.append((np.array([0.,0.,10.,amp]),38.,1.,True))
    for amp in (-5.,5.):
        plan.append((np.array([amp,0.,10.,8.]),38.,1.,True))
    plan.extend([(refinements[0],38.,1.,True),(np.array([0.,0.,0.,8.]),38.,.5,True),
                 (np.array([0.,0.,10.,8.]),39.5,.7,True)])
    unique = {}
    for x,w,p,lock in plan:
        unique[(tuple(np.round(x,3)),w,p,lock)] = (x,w,p,lock)
    outcomes = []
    for j,(x,desired,fraction,lock) in enumerate(unique.values()):
        name=f'D1_方案{j:02d}'
        result, trace = replay_candidate(fam,base,sole,cx,x,desired,fraction,lock)
        result['id']=name
        if trace:
            table(name+'_逐帧.csv',trace)
        outcomes.append(result)
        print(name,result['status'],round(result['angle_peak_deg'],5),result.get('peak_torque_Nm'),flush=True)
    passed = [r for r in outcomes if r['status']=='passed_quasistatic_samples']
    best = min(passed,key=lambda v:v['angle_peak_deg']) if passed else None
    windows = {str(int(w)): [r['id'] for r in passed if r['angle_peak_deg']<=w+1e-7] for w in WINDOWS}
    output = dict(design='N0372',active_motor_order=['L.G1.J1','L.G1.J5','L.G2.J1','L.G2.J5',
                  'R.G1.J1','R.G1.J5','R.G2.J1','R.G2.J5'], limits_mm=limits, pitch_limit_deg=TARGET_BOUNDS_DEG,
                  pitch_deviation_limit_deg=PITCH_CHANGE_DEG, source_frames=len(raw), search_grid_count=len(mesh),
                  search_grid=[dict(parameters_mm=x,minimum_sample_window_deg=y) for y,x in geometry_only],
                  refinements=diagnostics, evaluated=outcomes, fixed_windows=windows, best_complete=best,
                  initial_target_height_mm=800., terminal_target_height_mm=450.,
                  hardware_limits=dict(hard=None,controller=None,encoder_zero=None),
                  original_motor_bounds=bounds_per_motor(motors(raw)), original_stagger_mm=abs(fam.xyz[0,0,3,0]-fam.xyz[0,1,3,0])*1000)
    dump('D1_复规划与角窗.json',output)
    table('D1_电机行程及中位.csv',[dict(path='原394mm_C2',**v) for v in output['original_motor_bounds']]+
          [dict(path=r['id'],**v) for r in passed for v in r['motor_bounds']])


def fine_seam(raw, base, sole, cx, fam):
    sweep=[]
    for j,(amplitude,initial_shift) in enumerate(product((.25,.75,1.5,2.5,3.5), (0.,10.))):
        x=np.array([0.,0.,initial_shift,amplitude])
        fit,trace=replay_candidate(fam,base,sole,cx,x,39.5,1.,True)
        fit['id']=f'D1_接缝细化{j:02d}'
        if trace:
            table(fit['id']+'_逐帧.csv',trace)
        sweep.append(fit)
        print(fit['id'],fit['status'],fit['angle_peak_deg'],fit.get('peak_torque_Nm'),flush=True)
    dump('D1_接缝细化.json',dict(settings=dict(right_H_mm=[.25,.75,1.5,2.5,3.5],initial_x_mm=[0.,10.],
             first_touch_H_mm=394.,target_window_deg=39.5),
         trials=sweep, baseline_sha_context='archived 394 mm C2'))


if __name__ == '__main__':
    main()
