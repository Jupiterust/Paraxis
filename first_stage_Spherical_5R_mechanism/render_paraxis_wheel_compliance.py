"""Plot actual wheel loads, slider travel, contact margins, and end state results."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np

from paraxis_wheel_compliance import OUT


plt.rcParams.update({'font.sans-serif':['Microsoft YaHei'],'axes.unicode_minus':False})


def read(path):
    with (OUT/path).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def column(rows,k):
    return np.array([float(row[k]) if row[k] else np.nan for row in rows])


def plot_trace(h):
    cases=[('刚性安装',f'{h}mm_扭簧_刚性轨迹.csv','#245984','-'),
           ('最低摩擦指标候选',f'{h}mm_扭簧_弹性轨迹.csv','#088076','--'),
           ('同一柔顺件对照',f'{h}mm_扭簧_同一柔顺件.csv','#ae5725',':')]
    fig,axes=plt.subplots(3,2,figsize=(12,9),dpi=150,layout='constrained',sharex=True)
    metrics=[('O_height_mm','O 离地高度（mm）'),('L_wheel_N','左主轮法向力（N）'),
             ('compression_L_mm','左轮导轨压缩（mm）'),('peak_joint_Nm','八台电机中最大力矩（N·m）'),
             ('cop_margin_mm','两足最小 CoP 边缘裕量（mm）'),('friction_util','最大摩擦利用率')]
    for title,path,color,style in cases:
        if not (OUT/path).exists():
            continue
        rows=read(path)
        tt=np.linspace(0.,1.,len(rows))
        for ax,(key,label) in zip(axes.flat,metrics):
            ax.plot(tt,column(rows,key),label=title,color=color,ls=style,lw=1.8)
            ax.set_ylabel(label)
            ax.grid(alpha=.22)
    axes[1,1].axhline(11.16,color='#b05749',lw=.85)
    axes[2,0].axhline(3.,color='#777d83',lw=.85)
    axes[0,1].axhline(29.43,color='#777d83',lw=.85)
    for ax in axes[2]:
        ax.set_xlabel('各自路径的归一化进度')
    axes[0,0].legend(fontsize=8,loc='best')
    fig.suptitle(f'N0372 · {h} mm 首触基准 · 保留脚掌扭簧')
    fig.savefig(OUT/f'{h}mm_刚柔轮接触对照.png',facecolor='white')
    plt.close(fig)


def end():
    store=json.loads((OUT/'轮式终点与单轮地面高差.json').read_text('utf-8'))
    n=('rigid','4_15_0','4_20_0','4_15_0_E8','8_5_5','6_15_0')
    labels=('刚性','4/15/0','4/20/0','4/15/0，外伸8','8/5/5','6/15/0')
    fig,axs=plt.subplots(1,2,figsize=(11,4.6),layout='constrained',dpi=155)
    x=np.arange(len(n))
    comp=[store[v]['final']['compression_L_mm'] for v in n]
    foot=[store[v]['final']['foot_gap_mm'] for v in n]
    axs[0].bar(x-.17,comp,.34,label='静态压缩')
    axs[0].bar(x+.17,foot,.34,label='足掌离地')
    axs[0].set(xticks=x,xticklabels=labels,ylabel='mm',title='450 mm 轮式终点')
    axs[0].tick_params(axis='x',rotation=20)
    axs[0].legend()
    for item,title in zip(n,labels):
        rows=[z for z in store[item]['retuned'] if z.get('retuned')]
        if not rows:
            continue
        y=[abs(max((z['trim_L_deg'],z['trim_R_deg']),key=abs)) for z in rows]
        axs[1].plot([z['step_left_mm'] for z in rows],y,'o-',label=title)
    axs[1].set(xlabel='左主轮地面高差（mm）',ylabel='两腿最大俯仰微调（°）',title='保持两主轮与双辅助轮接地')
    axs[1].legend()
    for ax in axs:
        ax.grid(alpha=.2)
    fig.suptitle('轮式终点 · 刚度 / 行程 / 预紧')
    fig.savefig(OUT/'轮式终点与高差对照.png',facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    plot_trace(397)
    plot_trace(450)
    end()
