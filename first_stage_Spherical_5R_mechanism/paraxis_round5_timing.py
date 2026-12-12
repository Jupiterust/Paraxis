"""Illustrative time parametrizations and current/thermal data for short-load paths."""

import csv

import numpy as np
from scipy.interpolate import PchipInterpolator

import paraxis_round5_loads as data


ETA=.80
GEAR=15.
KT=.39
RATED=11.16
PEAK=30.47
CURRENT_LIMIT=6.51
NOMINAL_CURRENT=.93/KT


def get(name):
    with (data.OUT/name).open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))


def columns(rows,names):
    return np.array([[float(r[n]) for n in names] for r in rows])


def time_scale(rows,duration,dwell=.10):
    s=columns(rows,['path_s']).ravel()
    q=columns(rows,[f'M{i}_angle_rel_deg' for i in range(1,9)])
    tau=columns(rows,[f'M{i}_Nm' for i in range(1,9)])
    com=columns(rows,['COM_X_mm','COM_Y_mm','COM_Z_mm'])/1000
    mass_force=data.SC.mass*data.G
    t=np.unique(np.r_[np.linspace(0.,duration,1+int(np.ceil(duration/.002))),
                      np.linspace(duration,duration+dwell,1+int(np.ceil(dwell/.002)))])
    u=np.clip(t/duration,0.,1.)
    v=u**3*(10.+u*(-15.+6.*u))
    rate=30.*u**2*(1.-u)**2/duration
    acceleration=60.*u*(1.-u)*(1.-2.*u)/duration**2
    p_f=PchipInterpolator(s,com)
    bg=p_f(v,2)*rate[:,None]**2+p_f(v,1)*acceleration[:,None]
    motor_q=PchipInterpolator(s,q)
    o_rpm=motor_q(v,1)*rate[:,None]/6.
    tor=PchipInterpolator(s,tau)(v)
    current=tor/(ETA*GEAR*KT)
    dt=np.diff(t)
    integrate=lambda z:np.sum(.5*(z[1:]+z[:-1])*dt[:,None],axis=0)
    excess=abs(tor)>RATED
    rows=[]
    for i,(a,b) in enumerate(zip(t,v)):
        q=dict(time_s=a,path_s=b,hold=i>0 and a>duration,COM_accel_X_m_s2=bg[i,0],
               COM_accel_Y_m_s2=bg[i,1],COM_accel_Z_m_s2=bg[i,2])
        for k in range(8):
            q[f'M{k+1}_joint_output_Nm']=tor[i,k]
            q[f'M{k+1}_joint_rpm']=o_rpm[i,k]
            q[f'M{k+1}_motor_rpm']=o_rpm[i,k]*GEAR
            q[f'M{k+1}_estimated_current_A']=current[i,k]
        rows.append(q)
    thermal={}
    I2=(current/NOMINAL_CURRENT)**2
    for tc in (5.,15.,45.):
        for initial in (.25,.50,.80):
            state=np.full(8,initial)
            maximum=state.copy()
            for j,step in enumerate(dt):
                memory=np.exp(-step/tc)
                state=memory*state+(1.-memory)*(I2[j]+I2[j+1])/2.
                maximum=np.maximum(maximum,state)
            thermal[f'tau_{tc:g}_initial_{initial:.2f}']=dict(max_by_joint=maximum,end_by_joint=state)
    return dict(transfer_s=duration,terminal_hold_s=dwell,peak_output_Nm=abs(tor).max(),
                peak_current_A=abs(current).max(),peak_joint_rpm=abs(o_rpm).max(),peak_motor_rpm=abs(o_rpm).max()*GEAR,
                peak_COM_inertial_force_estimate_N=data.SC.mass*np.linalg.norm(bg,axis=1).max(),
                COM_inertial_to_weight_ratio=data.SC.mass*np.linalg.norm(bg,axis=1).max()/mass_force,
                duration_above_continuous_s=integrate(excess.astype(float)),
                rms_current_A=np.sqrt(integrate(current**2)/t[-1]),I2t_A2s=integrate(current**2),
                all_samples_under_default_current_and_peak_reference=bool(abs(current).max()<CURRENT_LIMIT and
                                                                        abs(tor).max()<PEAK),
                illustrative_normalized_thermal_models=thermal),rows


def main():
    result={}
    for k in ('24Nm','22Nm'):
        rows=get(f'短时单足候选_{k}_准静态.csv')
        for duration in (.75,1.5,3.):
            res,series=time_scale(rows,duration)
            case=f'{k}_{duration:g}s'
            result[case]=res
            print(case,res['peak_current_A'],res['peak_motor_rpm'],
                  res['COM_inertial_to_weight_ratio'],max(res['duration_above_continuous_s']),flush=True)
            data.write_csv(f'短时工况_{case}.csv',series)
    data.write_json('短时载荷_时间与热模型.json',dict(assumptions=dict(efficiency=ETA,gear_ratio=GEAR,
         motor_KT_Nm_A=KT,motor_nominal_current_A=NOMINAL_CURRENT,current_limit_A=CURRENT_LIMIT,
         missing_device_inputs=['phase/RMS current convention','phase resistance and temperature coefficient',
         'winding–case thermal resistance and winding time constant','case–ambient thermal resistance and time constant',
         'temperature limits and actual initial temperature','joint speed/voltage envelope','installed cooling',
         'real drive current and data logging calibration','gearbox peak rating','measured component inertias']),
         runs=result))


if __name__=='__main__':
    main()
