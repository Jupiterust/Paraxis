"""Plot the comparative wrench and time-domain screening traces."""

import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import paraxis_round5_loads as d
import paraxis_round5_timing as t


def main():
    report=json.loads((d.OUT/'统一载荷_五杆与球面雅可比.json').read_text('utf-8'))
    f,ax=plt.subplots(1,2,figsize=(11,4.2),layout='constrained')
    groups=np.arange(4)
    for j,name in enumerate(('pose_A','pose_B')):
        val=report[name]['cases']
        label=('24 Nm pose','22 Nm pose')[j]
        ax[0].bar(groups+(j-.5)*.34,val[0]['fiver_total_Nm'],.34,label=label)
        ax[1].bar(groups+(j-.5)*.34,abs(np.asarray(val[0]['active_right_Nm'])),.34,label=label)
        ax[1].scatter(groups+(j-.5)*.34,abs(np.asarray(val[1]['active_right_Nm'])),c='black',s=14,zorder=5,
                      label='Balanced COM line' if j==0 else None)
    ax[0].set(xticks=groups,xticklabels=[r'$\phi_1$',r'$\theta_1$',r'$\phi_2$',r'$\theta_2$'],
              title='Lower mechanism and identical Fz at E',ylabel='Generalized torque (N·m)')
    ax[1].axhline(11.16,c='#aa5348',ls='--',label='Continuous reference')
    ax[1].set(xticks=groups,xticklabels=['R1','R2','R3','R4'],title='Joint output with component gravity',ylabel='Absolute torque (N·m)')
    for b in ax:
        b.legend()
        b.grid(axis='y',alpha=.2)
    f.savefig(d.OUT/'统一载荷_力矩映射对照.png',dpi=160)
    plt.close(f)

    f,ax=plt.subplots(2,2,figsize=(12,6.5),layout='constrained')
    for i,label in enumerate(('24Nm','22Nm')):
        rows=t.get(f'短时工况_{label}_1.5s.csv')
        times=t.columns(rows,['time_s']).ravel()
        tau=t.columns(rows,[f'M{k}_joint_output_Nm' for k in range(1,9)])
        motor=t.columns(rows,[f'M{k}_motor_rpm' for k in range(1,9)])
        for k in range(8):
            ax[0,i].plot(times,tau[:,k],lw=.9,label=f'M{k+1}')
            ax[1,i].plot(times,motor[:,k],lw=.9,label=f'M{k+1}')
        for y in (-11.16,11.16):
            ax[0,i].axhline(y,c='.45',lw=.75,ls='--')
        for a in ax[:,i]:
            a.axvline(1.5,color='.5',lw=.75,ls=':')
            a.grid(alpha=.2)
        ax[0,i].set(title=label+' candidate',ylabel='Quasi-static torque (N·m)')
        ax[1,i].set(xlabel='Illustrative time (s)',ylabel='Motor-side speed (rpm)')
    ax[0,1].legend(ncols=4,fontsize=8)
    f.savefig(d.OUT/'短时单足候选_力矩与转速.png',dpi=160)
    plt.close(f)


if __name__=='__main__':
    main()
