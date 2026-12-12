"""Expanded wheel, angle, and quasi-static motor screen for Paraxis."""

import csv
import json

import numpy as np
from scipy.stats import qmc

import search_footwheel as k
import search_footwheel_b as b
from refine_footwheel_b import matrices
from screen_planar_stance import foot_jacobian


OUT = b.OUT / "第二轮"
G = 9.81
MASSES = (15, 20, 25)
WHEEL_MASSES = (.5, 1, 1.5, 2, 3, 3.75)
RATED = 0.93 * 15
CURRENT = .39 * 6.51 * 15
EFF = (.65, .80, .90, 1.)
GAIT_SPEED = .25
CYCLE = 4.
WIDTHS = (20, 30, 40, 60)
BOUNDS = b.BOUNDS.copy()
BOUNDS[[5, 6, 9]] = [[50, 150], [.12, .70], [-25, 25]]


def sample(bounds, power, seed):
    u = qmc.Sobol(len(bounds), scramble=True, seed=seed).random_base2(power)
    return qmc.scale(u, bounds[:, 0], bounds[:, 1])


def csv_rows(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def reface(q, pitch=0):
    """Evaluate an array of standing/gait poses and get point Jacobians."""
    q = np.asarray(q)
    pose, valid = k.inverse(q[:, :10], np.broadcast_to([0., -750.], (len(q), 2)))
    e = b.evaluate(q, pose, pitch)
    return pose, valid, e


def walk(row, samples=201):
    q = np.broadcast_to(row[:13], (samples, 13))
    x = np.linspace(-100, 100, samples)
    p, valid = k.inverse(q[:, :10], np.column_stack((x, np.full(samples, -750))))
    ev = b.evaluate(q, p, 0.)
    ev.update(pose=p, pitch=np.zeros(samples), valid=valid.all(), x=x)
    return ev


def wheel_reaction(row, ev, mass, wheel_mass, auxiliary_mass=.25, central=True):
    """Use a gravitating residual body at O, two wheels, and one or two casters."""
    xw = ev['world'][-1][-1, 0]
    xa = ev['caster'][-1, 0]
    count = 1 if central else 2
    xcom = (2 * wheel_mass * xw + count * auxiliary_mass * xa) / mass
    share = (xcom - xa) / (xw - xa)
    return share, xcom


def motor_loads(row, switch, stride, mass, wheel_mass, auxiliary_mass=.25, central=True):
    """Sagittal motor loads, with all assembly mass included in the specified total."""
    jw_gait = matrices(row, stride)
    jt = matrices(row, switch)
    jy_e, jy_w, jy_a = (j[:, 1, :] / 1000 for j in jt)
    je, jw, ja = (j[:, 1, :] / 1000 for j in jw_gait)
    auxiliary_per_leg = auxiliary_mass / (2 if central else 1)
    gait_gravity = -G*(wheel_mass*jw + auxiliary_per_leg*ja)
    gait_dual = je*(mass*G/2) + gait_gravity
    gait_single = je*(mass*G) + gait_gravity
    share, com = wheel_reaction(row, switch, mass, wheel_mass, auxiliary_mass, central)
    wheel = G*(jy_w[-1]*(mass*share/2-wheel_mass)
               + jy_a[-1]*(mass*(1-share)/2-auxiliary_per_leg))
    on_e = switch['contacts'][:, 0, None]
    force_direction = np.where(on_e, jy_e, jy_w)
    switch_load = force_direction*(mass*G/2) - G*(jy_w*wheel_mass + jy_a*auxiliary_per_leg)
    switch_load[-1] = wheel
    wc = switch['world'][-1]/1000.
    # Map point-mass inertia to phi and to the geometric pivot O.
    j = jt[1]/1000.
    inertia = wheel_mass*np.swapaxes(j, 1, 2)@j
    gravity = -G*wheel_mass*jy_w
    sweep_speed = np.abs(np.gradient(switch['gamma'],switch['t'],axis=0))
    gait_motor = np.abs(np.gradient(np.rad2deg(np.unwrap(np.arctan2(
                np.stack([stride['pose'][0][:,0],stride['pose'][1][:,0]],axis=1),
                -np.stack([stride['pose'][0][:,1],stride['pose'][1][:,1]],axis=1)),axis=0)),
                stride['x']/1000.,axis=0))*GAIT_SPEED
    # Both motors in a spherical group turn equally for theta fixed at 90 degrees.
    # The normalized transverse generalized load is zero in this sagittal model.
    return dict(stand=float(abs(gait_dual[len(je)//2]).max()/2),
                dual=float(abs(gait_dual).max()/2),single=float(abs(gait_single).max()/2),
                wheel=float(abs(wheel).max()/2),switch=float(abs(switch_load).max()/2),
                roll_inertia_min=float(wheel_mass*np.sum(wc**2,axis=1).min()),
                roll_inertia_max=float(wheel_mass*np.sum(wc**2,axis=1).max()),
                sagittal_inertia_max=float(np.linalg.eigvalsh(inertia)[:,1].max()),
                wheel_gravity_max=float(abs(gravity).max()/2),
                wheel_gravity_at_stand=float(abs(gravity[0]).max()/2),
                wheel_gravity_at_roll=float(abs(gravity[-1]).max()/2),
                wheel_mass_com_x=float(com),drive_load_share=float(share),
                switch_speed_rpm=float(sweep_speed.max()/CYCLE/6),
                gait_speed_rpm=float(gait_motor.max()/6))


def sources():
    path = b.OUT/'方案B_候选与细化统计.json'
    return {x['name'].split('_')[0]: np.array(x['parameters'])
            for x in json.loads(path.read_text('utf-8'))['candidates']}


def candidate_seeds(data):
    # Rank standing and two-foot rolling vertical wrenches before more expensive route tests.
    q = data[:, :13]
    pose, _, _ = reface(q)
    je = foot_jacobian(*pose[:3],q[:,4])
    stand = np.max(abs(je[:, 1, :]), axis=1)
    ocod = q[:,0]+q[:,1]
    heights = abs(q[:,7]-450)
    selected = set()
    for max_diameter in (140,180,200,240,300):
        for window in WIDTHS:
            ix = np.flatnonzero((2*q[:,5]<=max_diameter)&(data[:,15]<=window))
            if not len(ix):
                continue
            coords = (stand+4*heights, ocod+3*heights, data[:,15]+heights,
                      heights+.015*stand, -data[:,16]+2*heights, -data[:,19]+2*heights,
                      abs(q[:,9])+heights, abs(q[:,6]-.35)*100+heights,
                      stand+1.0*ocod+4*heights)
            for score in coords:
                selected.update(ix[np.argsort(score[ix])[:10]])
    return data[sorted(selected)]


def summarize(data, mode, bounds):
    entries=[]
    for radius_range in ((50,75),(75,100),(100,125),(125,150),(50,150)):
        subset=data[(data[:,5]>=radius_range[0])&(data[:,5]<=radius_range[1])]
        for window in WIDTHS:
            for s_max,pitch_max in ((.55,15),(.70,15),(.55,25),(.70,25)):
                rows=subset[(subset[:,15]<=window)&(subset[:,6]<=s_max)&(abs(subset[:,9])<=pitch_max)]
                entries.append(dict(来源=mode,轮径下限_mm=2*radius_range[0],轮径上限_mm=2*radius_range[1],
                    方位窗_deg=window,比例上限=s_max,俯仰上限_deg=pitch_max,通过=len(rows),
                    高度400到425=sum(rows[:,7]<425),高度425到450=sum((rows[:,7]>=425)&(rows[:,7]<450)),
                    高度450到475=sum((rows[:,7]>=450)&(rows[:,7]<475)),高度475到500=sum(rows[:,7]>=475),
                    高度450正负5=sum(abs(rows[:,7]-450)<=5),
                    OC最小_mm=float(rows[:,0].min()) if len(rows) else '',
                    OD最小_mm=float(rows[:,1].min()) if len(rows) else ''))
    return entries


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    studies=[]
    data=[]
    summaries=[]
    bounds=BOUNDS.copy()
    focused=bounds.copy()
    focused[5]=[50,100]
    for name, limits, power, seed in [('全轮径范围',bounds,19,181),('小轮加密',focused,18,193)]:
        ans, counts=b.screen(sample(limits,power,seed))
        studies.append(dict(name=name, samples=2**power, bounds=limits.tolist(), counts=counts.tolist()))
        data.append(ans)
        summaries.extend(summarize(ans,name,limits))
        print(name,len(ans),flush=True)
    merged=np.concatenate(data)
    local_centers=candidate_seeds(merged)
    # A low-discrepancy spread around globally distinct seeds. Force 450 mm in half the runs.
    ix=np.random.default_rng(207).choice(len(local_centers), min(len(local_centers), 75), replace=False)
    selected=np.vstack((list(sources().values()),local_centers[ix]))
    spread=np.array([34,55,6,7,.075,15,.065,25,8,8,35,12])
    offset=qmc.Sobol(12,scramble=True,seed=211).random_base2(10)*2-1
    local=np.concatenate([np.clip(s[:12]+offset*spread,bounds[:,0],bounds[:,1]) for s in selected])
    local[::2,7]=450.
    candidates,counts=b.screen(local)
    studies.append(dict(name='局部细化', samples=len(local),half_widths=spread.tolist(), counts=counts.tolist()))
    summaries.extend(summarize(candidates,'局部细化',bounds))
    print('局部细化',len(candidates),flush=True)
    merged=np.vstack((merged,candidates,np.load(b.OUT/'局部与全局候选.npy')))
    shortlist=np.vstack((list(sources().values()),candidate_seeds(merged)))
    results=[]
    checked=[]
    for i,row in enumerate(shortlist):
        ev=b.route(row,181)
        if not ev['valid']:
            continue
        ws=walk(row,81)
        if not ws['valid']:
            continue
        score=motor_loads(row,ev,ws,20,1)
        first=int(np.flatnonzero(ev['contacts'][:,1])[0])
        info=dict(name=list(sources())[i] if i<5 else f'N{i-4:04d}',row=row.tolist(), motor=score,
                  transition_min_gap=float(ev['min_clear'].min()),
                  caster_at_drive_contact=float(ev['caster_gap'][first]),
                  foot_max_offset=float(abs(ev['world'][3][:first,0]).max()))
        results.append(info)
        checked.append(row)
    np.save(OUT/'扩展数值候选.npy',np.array(checked))
    (OUT/'扩展搜索原始统计.json').write_text(json.dumps(dict(studies=studies,checked=len(shortlist),
                verified=len(results)),ensure_ascii=False,indent=2),'utf-8')
    (OUT/'几何与快速力矩筛选.json').write_text(json.dumps(results,ensure_ascii=False,indent=2),'utf-8')
    csv_rows(OUT/'轮径与搜索边界敏感性.csv',summaries)
    print('verified',len(results),flush=True)


if __name__ == '__main__':
    main()
