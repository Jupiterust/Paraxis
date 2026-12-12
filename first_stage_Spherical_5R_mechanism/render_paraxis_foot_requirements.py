"""Render ankle demands and the 200 mm candidate's first-touch limitation."""

import csv

import matplotlib.pyplot as plt
import numpy as np

from paraxis_foot_requirements import OUT


plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})
COLORS=('#16657a','#b04c2c')


def read(name):
    with (OUT/name).open(encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


def column(rows,key):
    return np.array([float(x[key]) if x[key] else np.nan for x in rows])


def plot_trace(stem,title,offset=0):
    rows=read(stem+'.csv')
    ticks=column(rows,'progress')
    touch=next(i for i,row in enumerate(rows) if row['phase']=='zero_touch')
    t=np.where(ticks<=touch,ticks/touch,1.+(ticks-touch)/(ticks[-1]-touch))
    fig,a=plt.subplots(3,2,figsize=(12,10),dpi=150,layout='constrained')
    for axis in (a[0,0],a[0,1],a[1,0],a[1,1]):
        axis.axvspan(1,2,color='#c5dcd7',alpha=.30)
        axis.axvline(1,color='#52696e',lw=1,ls=':')
        axis.set_xticks(np.linspace(0,2,5),['站立','靠近中段','零载首触','加载中段','20% 体重'])
    for i,(leg,direction) in enumerate((('L','左'),('R','右'))):
        color=COLORS[i]
        pitch=column(rows,f'{leg}_sole_rel_pitch_deg_1')
        force=np.array([column(rows,f'{leg}_sole_force_xyz_N_{j+1}') for j in range(3)])
        moments=np.array([column(rows,f'{leg}_sole_moment_xyz_Nm_{j+1}') for j in range(3)])
        cop=np.array([column(rows,f'{leg}_cop_xy_from_E_mm_{j+1}') for j in range(2)])
        a[0,0].plot(t,pitch,color=color,label=direction)
        for j,axis in enumerate('XYZ'):
            a[0,1].plot(t,moments[j],color=color,ls=('--','-',':')[j],label=direction+axis)
        a[1,0].plot(t,force[2],color=color,label=direction+'脚法向')
        a[1,0].plot(t,np.hypot(*force[:2]),'--',color=color,label=direction+'脚切向')
        a[1,0].plot(t,column(rows,f'{leg}_wheel_force_xyz_N_3'),':',color=color,label=direction+'主轮法向')
        a[1,1].plot(t,cop[0],color=color,label=direction+'脚前后')
        a[1,1].plot(t,cop[1],'--',color=color,label=direction+'脚左右')
        a[2,0].plot(pitch[:touch+1],moments[1,:touch+1],color=color,label=direction+'脚靠近')
        a[2,0].plot(pitch[touch:],moments[1,touch:],color=color,ls='--',lw=3,alpha=.5,label=direction+'脚加主轮载荷')
        a[2,1].plot(*cop,color=color,label=direction)
    a[0,0].set(title='脚掌相对 CPE 的俯仰',ylabel='角度（°）')
    a[0,1].set(title='各轴保持力矩',ylabel='N·m')
    a[1,0].set(title='足底与主轮接触载荷',ylabel='N')
    a[1,1].set(title='压力中心 CoP 相对 E',ylabel='mm')
    a[2,0].set(title='俯仰力矩与相对角度',ylabel='N·m',xlabel='相对 CPE 俯仰（°）')
    a[2,1].add_patch(plt.Rectangle((offset-90,-50),180,100,fill=False,edgecolor='#8c9b9d',lw=1.25))
    a[2,1].set(title='足底平面 CoP',xlabel='前后（mm）',ylabel='左右（mm）',xlim=(offset-94,offset+94),ylim=(-54,54))
    for axis in a.flat:
        axis.legend(loc='best',fontsize=8,ncol=2)
        axis.grid(alpha=.22)
    fig.suptitle(title,fontsize=16)
    fig.savefig(OUT/(stem+'.png'),facecolor='white')
    plt.close(fig)


def plot_limit():
    name='N0524-200_无解路径诊断'
    x=read(name+'.csv')
    t=column(x,'progress')
    mask=np.array([r['feasible']=='True' for r in x])
    fig,axes=plt.subplots(2,2,sharex=True,figsize=(11,7),layout='constrained',dpi=155)
    for a in axes.flat:
        a.fill_between(t,0,1,where=~mask,transform=a.get_xaxis_transform(),color='#fae6df')
        a.grid(alpha=.22)
    for color,leg in zip(COLORS,('L','R')):
        axes[0,0].plot(t,column(x,leg+'_deg'),color=color,label=leg)
        axes[0,1].plot(t,column(x,leg+'_main_gap_mm'),color=color,label=leg+' 主轮')
        axes[0,1].plot(t,column(x,leg+'_aux_gap_mm'),color=color,ls='--',label=leg+' 辅助轮')
        axes[1,0].plot(t,column(x,leg+'_ankle_2_Nm'),color=color,ls=':',label=leg+' 俯仰')
    axes[1,0].plot(t,column(x,'lower_pitch_Nm'),color='#4e6455',label='至少一脚所需保持力矩下界')
    axes[1,0].axhline(20.,color='#555',ls='--',label='20 N·m 试验上限')
    axes[1,1].plot(t,column(x,'required_rearward_support_mm'),color='#4e6455',label='从最近 E 向后至质心')
    axes[1,1].axhline(90.,color='#555',ls='--',label='90 mm 基准后缘')
    for a,y,title in zip(axes.flat,('°','mm','N·m','mm'),('脚掌相对俯仰','轮组离地高度','力矩与必要下界','后向支撑距离下界')):
        a.set(ylabel=y,title=title);a.legend(fontsize=8)
    fig.suptitle('N0524-200 · 红底为力平衡失败的诊断路径')
    fig.savefig(OUT/(name+'.png'),facecolor='white')
    plt.close(fig)


def main():
    plot_trace('N0372_基准足底需求','N0372 · 397 mm 零载首触 · 180 × 100 mm 足底')
    plot_trace('N0372_450mm_脚掌载荷','N0372 · 450 mm 零载首触 · 180 × 100 mm 足底')
    for h in (397,450):
        if (OUT/f'N0372_{h}mm_扭簧载荷.csv').exists():
            plot_trace(f'N0372_{h}mm_扭簧载荷',f'N0372 · {h} mm 首触 · 双侧共用理想扭簧规律')
    if (OUT/'N0372_450mm_后置足底扭簧载荷.csv').is_file():
        plot_trace('N0372_450mm_后置足底扭簧载荷','N0372 · 450 mm 首触 · 偏置足底和理想预紧扭簧',offset=-60)
    plot_limit()


if __name__=='__main__':
    main()
